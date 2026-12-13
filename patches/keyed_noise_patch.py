#!/usr/bin/env python3
"""Apply atom-identity-keyed diffusion noise to a boltz-src checkout.

    python3 patches/keyed_noise_patch.py <repo_root>        # apply
    python3 patches/keyed_noise_patch.py <repo_root> --check # report only

Env-gated and INERT by default. With `BOLTZ_KEYED_NOISE` unset or "0" the
sampler takes exactly the upstream code path, so declaring this patch state does
not change the behaviour of any other job -- the same argument that let the
basin-init and drop-leaving states be declared without reverting them first.

WHAT IT CHANGES
---------------
Three draws inside `AtomDiffusion.sample()`:

  1. the initial noise           `init_sigma * torch.randn(shape)`
  2. the per-step noise          `sqrt(noise_var) * torch.randn(shape)`
  3. the per-step augmentation   `compute_random_augmentation(multiplicity, ...)`

(1) and (2) become `src/keyed_noise.py`'s field, a pure function of
(seed, stream, sample, atom identity, component). (3) is made reproducible by
seeding the global generator from (seed, step) immediately before the call --
the augmentation is a whole-complex rotation and translation carrying no atom
index, so this is enough to make two paired runs share it, and it avoids
reimplementing upstream's rotation construction.

WHY
---
`reports/RETRACTION_selection_not_ruled_out.md` section 4: a phospho peptide
carries four atoms its unmodified counterpart does not, so two runs sharing a
`BOLTZ_SEED` consume the stream differently and the atoms they share do NOT
receive the same noise. Every paired-state measurement in this project has
therefore confounded the chemistry with a complete re-draw of the noise field,
against a per-record run-to-run median of 0.171 A. After this patch a paired run
differs in the chemistry and in nothing else.

REFUSALS, rather than silent wrong answers
------------------------------------------
  * `fk_steering` resamples and permutes trajectory rows mid-run, which destroys
    the sample-index correspondence the coupling depends on. Refuse.
  * a batch holding more than one record would need per-row record identity;
    this path already assumes one (upstream calls
    `compute_random_augmentation(multiplicity)` and then einsums it against
    `B*multiplicity` rows, which is only consistent at B=1). Assert it.
  * colliding atom keys mean two atoms share a noise vector. Refuse.
"""

from __future__ import annotations

import os
import sys

TARGET = os.path.join("boltz-src", "src", "boltz", "model", "modules", "diffusion.py")

# --- anchor 1: imports -------------------------------------------------------

A1_OLD = """    def sample(
        self,
        atom_mask,"""

A1_NEW = '''    def _keyed_noise(self, feats, shape, stream, multiplicity):
        """LOCAL PATCH (keyed-noise state): noise as a function of atom identity.

        Returns a tensor of `shape` = (multiplicity, n_atoms_padded, 3) whose
        value at every atom depends only on (BOLTZ_SEED, stream, sample index,
        that atom's chain/residue/name, component) -- never on the atom's
        position in the array or on how many atoms the record has. Two runs
        differing by the four phosphate atoms then agree exactly on every atom
        they share. See src/keyed_noise.py for the properties and
        tests/test_keyed_noise.py for the proofs.
        """
        import numpy as _np
        import torch as _torch

        if self._keyed_cache is None:
            _kn = _keyed_noise_module()
            keys = _kn.atom_keys_from_feats(feats, batch_index=0)
            _kn.assert_keys_unique(keys, context="AtomDiffusion.sample")
            self._keyed_cache = keys
            print(
                f"[keyed] atom-identity-keyed noise ON: {keys.shape[0]} atoms, "
                f"seed={self._keyed_seed}, all keys distinct",
                flush=True,
            )
        keys = self._keyed_cache

        if shape[1] != keys.shape[0]:
            raise ValueError(
                f"keyed noise: shape has {shape[1]} atoms but {keys.shape[0]} keys "
                f"were cached. The atom index space changed mid-sample; refusing "
                f"rather than mismatching noise to atoms."
            )
        if shape[0] != multiplicity:
            raise ValueError(
                f"keyed noise: {shape[0]} trajectory rows against multiplicity "
                f"{multiplicity}. This path assumes one record per batch (upstream "
                f"itself does, by einsumming compute_random_augmentation"
                f"(multiplicity) against the rows). Use a single-record split."
            )

        z = _keyed_noise_module().keyed_normal(
            keys, seed=self._keyed_seed, stream=int(stream),
            multiplicity=int(multiplicity), n_comp=int(shape[2]),
        )
        return _torch.as_tensor(
            _np.ascontiguousarray(z), device=self.device
        ).to(_torch.float32).reshape(shape)

    def sample(
        self,
        atom_mask,'''

# --- anchor 2: setup at the top of sample() ----------------------------------

A2_OLD = """        potentials = get_potentials()
        if steering_args["fk_steering"]:"""

A2_NEW = '''        # LOCAL PATCH (keyed-noise state). Inert unless BOLTZ_KEYED_NOISE is set.
        self._keyed_on = os.environ.get("BOLTZ_KEYED_NOISE", "0") not in ("0", "", "false")
        self._keyed_seed = int(os.environ.get("BOLTZ_SEED", "20261208"))
        # Cleared on EVERY call, deliberately. sample() runs once per record, and
        # the keys are a property of the record, not of the module. Caching them
        # on the module across calls -- which is what the first version of this
        # patch did -- means record 2 onwards silently inherits record 1's atom
        # identities whenever the two happen to pad to the same atom count, and
        # the shape guard below cannot see it because the shape is identical.
        # That would assign one record's noise field to another's atoms and still
        # produce a full set of plausible structures. Recomputing is ~1 ms
        # against 200 network evaluations, so there is nothing to trade.
        self._keyed_cache = None
        if self._keyed_on and steering_args["fk_steering"]:
            raise ValueError(
                "BOLTZ_KEYED_NOISE=1 with fk_steering: Feynman-Kac resampling "
                "permutes trajectory rows mid-run (see the resample_indices "
                "gather below), so sample i of one run stops corresponding to "
                "sample i of its pair and the noise coupling this patch exists "
                "to provide is destroyed. Refusing. Run paired experiments with "
                "steering off."
            )

        potentials = get_potentials()
        if steering_args["fk_steering"]:'''

# --- anchor 3: the initial noise draw ----------------------------------------

A3_OLD = """        init_sigma = sigmas[0]
        atom_coords = init_sigma * torch.randn(shape, device=self.device)"""

A3_NEW = """        init_sigma = sigmas[0]
        if self._keyed_on:
            atom_coords = init_sigma * self._keyed_noise(
                network_condition_kwargs["feats"], shape, 0, multiplicity
            )
        else:
            atom_coords = init_sigma * torch.randn(shape, device=self.device)"""

# --- anchor 4: the basin-init draw (same state must stay consistent) ---------

A4_OLD = """            atom_coords = (_full[None].expand(shape[0], -1, -1)
                           + init_sigma * torch.randn(shape, device=self.device))"""

A4_NEW = """            _binit = (
                self._keyed_noise(network_condition_kwargs["feats"], shape, 0, multiplicity)
                if self._keyed_on
                else torch.randn(shape, device=self.device)
            )
            atom_coords = (_full[None].expand(shape[0], -1, -1)
                           + init_sigma * _binit)"""

# --- anchor 5: the per-step augmentation -------------------------------------

A5_OLD = """            random_R, random_tr = compute_random_augmentation(
                multiplicity, device=atom_coords.device, dtype=atom_coords.dtype
            )"""

A5_NEW = '''            if self._keyed_on:
                # The augmentation is a whole-complex rotation and translation,
                # carrying no atom index, so making it a deterministic function
                # of (seed, step) is enough to make two paired runs share it --
                # and comparing two trajectories that were randomly rotated
                # differently at every step would otherwise mix a frame
                # difference into the state difference. Seeding the global
                # generator here is safe because every OTHER draw in this
                # function is keyed and therefore ignores it.
                torch.manual_seed((self._keyed_seed * 1000003 + step_idx) % (2**63 - 1))
            random_R, random_tr = compute_random_augmentation(
                multiplicity, device=atom_coords.device, dtype=atom_coords.dtype
            )'''

# --- anchor 6: the per-step noise draw ---------------------------------------

A6_OLD = """            eps = sqrt(noise_var) * torch.randn(shape, device=self.device)"""

A6_NEW = """            if self._keyed_on:
                eps = sqrt(noise_var) * self._keyed_noise(
                    network_condition_kwargs["feats"], shape, step_idx + 1, multiplicity
                )
            else:
                eps = sqrt(noise_var) * torch.randn(shape, device=self.device)"""

# --- anchor 7: the loader for src/keyed_noise.py -----------------------------

A7_OLD = """class AtomDiffusion(Module):"""

A7_NEW = '''def _keyed_noise_module():
    """Import src/keyed_noise.py from the repo, not from boltz's package tree.

    Loaded by path on purpose: the module is repo code under version control
    with its own test suite, and vendoring a copy into boltz-src would let the
    two drift -- which is the failure this repo's patch-state guard exists to
    prevent in the first place.
    """
    global _KEYED_NOISE_MOD
    try:
        return _KEYED_NOISE_MOD
    except NameError:
        pass
    import importlib.util as _ilu

    here = os.path.dirname(os.path.abspath(__file__))
    # boltz-src/src/boltz/model/modules/ -> up five to the repo root
    root = os.path.abspath(os.path.join(here, "..", "..", "..", "..", ".."))
    path = os.path.join(root, "src", "keyed_noise.py")
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"BOLTZ_KEYED_NOISE is set but {path} does not exist. The keyed-noise "
            f"patch is applied to boltz-src while the repo module it depends on is "
            f"missing; refusing to fall back to unkeyed noise silently."
        )
    spec = _ilu.spec_from_file_location("boltz_keyed_noise", path)
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _KEYED_NOISE_MOD = mod
    return mod


class AtomDiffusion(Module):'''

EDITS = [
    ("the _keyed_noise method", A1_OLD, A1_NEW),
    ("the gate and the fk_steering refusal", A2_OLD, A2_NEW),
    ("the initial noise draw", A3_OLD, A3_NEW),
    ("the basin-init noise draw", A4_OLD, A4_NEW),
    ("the per-step augmentation", A5_OLD, A5_NEW),
    ("the per-step noise draw", A6_OLD, A6_NEW),
    ("the keyed_noise module loader", A7_OLD, A7_NEW),
]


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    root = sys.argv[1]
    check_only = "--check" in sys.argv[2:]
    path = os.path.join(root, TARGET)
    if not os.path.exists(path):
        print(f"!! no {path}")
        return 1

    with open(path, encoding="utf-8") as fh:
        src = fh.read()

    if "_keyed_noise" in src and "BOLTZ_KEYED_NOISE" in src:
        print("== already applied (found BOLTZ_KEYED_NOISE in diffusion.py)")
        return 0

    if "import os" not in src.split("class ")[0]:
        print("!! diffusion.py does not import os at module level; refusing to guess")
        return 1

    # Every anchor must match EXACTLY ONCE. A half-applied edit is worse than
    # none, so all matches are verified before any write.
    for label, old, _new in EDITS:
        n = src.count(old)
        if n != 1:
            print(f"!! anchor for {label} matched {n} times, expected exactly 1")
            print(f"!! first line of the anchor: {old.splitlines()[0]!r}")
            return 1
    print(f"== all {len(EDITS)} anchors matched exactly once")

    if check_only:
        print("== --check given, nothing written")
        return 0

    for label, old, new in EDITS:
        src = src.replace(old, new, 1)
        print(f"   applied: {label}")

    with open(path, "w", encoding="utf-8") as fh:
        fh.write(src)
    print(f"== wrote {path}")
    print("== now declare the state:")
    print("     git -C boltz-src diff > patches/boltz-src-with-keyed.expected.diff")
    print("   and add the matching elif to scripts/ls6_unfrozen.slurm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
