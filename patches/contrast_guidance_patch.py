#!/usr/bin/env python3
"""Apply contrast guidance to a boltz-src checkout.

    python3 patches/contrast_guidance_patch.py <repo_root>        # apply
    python3 patches/contrast_guidance_patch.py <repo_root> --check # report only

Env-gated and INERT by default: with `BOLTZ_CONTRAST_PAIRS` unset the sampler
takes exactly the upstream code path, so declaring this state changes no other
job. The numerics live in `src/contrast_guidance.py`, which is unit-tested with
mutants; this patch only plumbs two things into Boltz:

  model.py      `Boltz1._ct_context()` -- if the record being validated is a
                guided record, load its partner's cached features, run the TRUNK
                for the partner, and pair the two atom sets by atom identity.
                Also, in dump mode, saves a record's features for later use as a
                partner. Result is stashed on `structure_module._ct`, assigned on
                EVERY forward (None when off) so a context can never leak from
                one record into the next.

  diffusion.py  in `AtomDiffusion.sample()`, immediately after the denoiser is
                called, evaluate the PARTNER's denoiser on the same noisy
                coordinates and add `w * (D_B - D_A)` on the shared atoms.

REQUIRES keyed noise (BOLTZ_KEYED_NOISE=1) and refuses without it: guidance on
unmatched noise would compare two unrelated draws and call it chemistry.
REFUSES fk_steering (it permutes trajectory rows mid-run).

The record id is not visible inside `forward`, so `src/structure_dump.py`'s
callback publishes it as `pl_module._record_id` before each validation batch.
A guided run with no record id raises rather than guessing.
"""

from __future__ import annotations

import os
import sys

MODEL = os.path.join("boltz-src", "src", "boltz", "model", "model.py")
DIFF = os.path.join("boltz-src", "src", "boltz", "model", "modules", "diffusion.py")

# ----------------------------------------------------------------------------
# model.py
# ----------------------------------------------------------------------------
M1_OLD = """        # Compute structure module
        if self.training and self.structure_prediction_training:"""

M1_NEW = """        # LOCAL PATCH (contrast guidance). Assigned on EVERY forward, None when off or
        # when this record has no partner, so a context cannot leak between records.
        self.structure_module._ct = self._ct_context(feats, recycling_steps)

        # Compute structure module
        if self.training and self.structure_prediction_training:"""

M2_OLD = """    def get_true_coordinates("""

M2_NEW = '''    def _ct_load(self, name):
        """Import src/<name>.py by path (the repo root is four levels above here)."""
        import importlib.util as _ilu
        import os as _os

        cache = self.__dict__.setdefault("_ct_mods", {})
        if name in cache:
            return cache[name]
        here = _os.path.dirname(_os.path.abspath(__file__))
        root = _os.path.abspath(_os.path.join(here, "..", "..", "..", ".."))
        path = _os.path.join(root, "src", name + ".py")
        if not _os.path.exists(path):
            raise FileNotFoundError(f"contrast guidance needs {path}, which is missing")
        spec = _ilu.spec_from_file_location(name, path)
        mod = _ilu.module_from_spec(spec)
        spec.loader.exec_module(mod)
        cache[name] = mod
        return mod

    def _ct_context(self, feats, recycling_steps):
        """LOCAL PATCH (contrast guidance). See patches/contrast_guidance_patch.py."""
        import os as _os

        ct = self._ct_load("contrast_guidance")
        rid = getattr(self, "_record_id", None)

        dump_dir = _os.environ.get("BOLTZ_CONTRAST_DUMPFEATS", "")
        if dump_dir:
            want = _os.environ.get("BOLTZ_CONTRAST_DUMP_IDS", "")
            if rid is None:
                raise RuntimeError("BOLTZ_CONTRAST_DUMPFEATS is set but no record id was "
                                   "published; structure_dump must be active")
            if want == "all" or rid in want.split(","):
                _os.makedirs(dump_dir, exist_ok=True)
                torch.save({k: v.detach().cpu() for k, v in feats.items() if torch.is_tensor(v)},
                           _os.path.join(dump_dir, f"{rid}.pt"))

        cfg = ct.config_from_env()
        if not cfg["on"] or self.training:
            return None
        if rid is None:
            raise RuntimeError("contrast guidance is on but no record id was published; "
                               "refusing to guess which record this is")
        partner = cfg["pairs"].get(rid)
        if partner is None:
            return None

        kn = self._ct_load("keyed_noise")
        path = _os.path.join(cfg["feats_dir"], f"{partner}.pt")
        if not _os.path.exists(path):
            raise FileNotFoundError(f"partner features for {partner!r} not found at {path}; "
                                    f"run the dump pass first")
        dev = feats["atom_pad_mask"].device
        fa = {k: v.to(dev) for k, v in torch.load(path, map_location="cpu").items()}

        with torch.no_grad():
            s_inputs = self.input_embedder(fa)
            s_init = self.s_init(s_inputs)
            z_init = (self.z_init_1(s_inputs)[:, :, None] + self.z_init_2(s_inputs)[:, None, :])
            rpe = self.rel_pos(fa)
            z_init = z_init + rpe
            z_init = z_init + self.token_bonds(fa["token_bonds"].float())
            s = torch.zeros_like(s_init)
            z = torch.zeros_like(z_init)
            mask = fa["token_pad_mask"].float()
            pair_mask = mask[:, :, None] * mask[:, None, :]
            for _ in range(recycling_steps + 1):
                s = s_init + self.s_recycle(self.s_norm(s))
                z = z_init + self.z_recycle(self.z_norm(z))
                if not self.no_msa:
                    z = z + self.msa_module(z, s_inputs, fa)
                if self.is_pairformer_compiled and not self.training:
                    pf = self.pairformer_module._orig_mod
                else:
                    pf = self.pairformer_module
                s, z = pf(s, z, mask=mask, pair_mask=pair_mask)

        kb = kn.atom_keys_from_feats(feats, 0)
        ka = kn.atom_keys_from_feats(fa, 0)
        real_b = feats["atom_pad_mask"][0].bool().cpu().numpy()
        real_a = fa["atom_pad_mask"][0].bool().cpu().numpy()
        idx_b, idx_a = ct.shared_index(kb, real_b, ka, real_a, context=f"{rid}<-{partner}")
        print(f"[contrast] {rid} guided against {partner}: {len(idx_a)} shared atoms, "
              f"{int(real_b.sum()) - len(idx_a)} unshared in {rid}, w={cfg['w']}", flush=True)
        return dict(
            kwargs=dict(s_trunk=s, z_trunk=z, s_inputs=s_inputs, feats=fa,
                        relative_position_encoding=rpe),
            idx_b=idx_b, idx_a=idx_a, n_a=int(fa["atom_pad_mask"].shape[1]),
            cfg=cfg, rid=rid, partner=partner,
        )

    def get_true_coordinates('''

# ----------------------------------------------------------------------------
# diffusion.py
# ----------------------------------------------------------------------------
D1_OLD = "def _keyed_noise_module():"

D1_NEW = '''def _contrast_module():
    """Import src/contrast_guidance.py by path (repo root is five levels above)."""
    global _CONTRAST_MOD
    try:
        return _CONTRAST_MOD
    except NameError:
        pass
    import importlib.util as _ilu

    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", "..", "..", "..", ".."))
    path = os.path.join(root, "src", "contrast_guidance.py")
    if not os.path.exists(path):
        raise FileNotFoundError(f"contrast guidance needs {path}, which is missing")
    spec = _ilu.spec_from_file_location("contrast_guidance", path)
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _CONTRAST_MOD = mod
    return mod


def _keyed_noise_module():'''

D2_OLD = """        self._keyed_cache = None
        if self._keyed_on and steering_args["fk_steering"]:"""

D2_NEW = """        self._keyed_cache = None
        # LOCAL PATCH (contrast guidance). Read once per call and CLEARED, so a
        # context set for one record can never be consumed by the next.
        _ct = getattr(self, "_ct", None)
        self._ct = None
        _ct_log = None
        _ct_cache = {}
        _ct_mod = None
        if _ct is not None:
            if not self._keyed_on:
                raise ValueError(
                    "contrast guidance requires BOLTZ_KEYED_NOISE=1: on unmatched noise "
                    "the two denoisers would be compared across unrelated draws"
                )
            if steering_args["fk_steering"]:
                raise ValueError("contrast guidance does not support fk_steering")
            _ct_mod = _contrast_module()
            if _ct["cfg"]["log_dir"]:
                _ct_log = _ct_mod.StepLog(_ct["cfg"]["log_every"])
        if self._keyed_on and steering_args["fk_steering"]:"""

D3_OLD = """                if steering_args["fk_steering"] and (
                    (
                        step_idx % steering_args["fk_resampling_interval"] == 0
                        and noise_var > 0
                    )
                    or step_idx == num_sampling_steps - 1
                ):
                    # Compute energy of x_0 prediction"""

D3_NEW = """                if _ct is not None:
                    # Evaluate the PARTNER's denoiser on this trajectory's own noisy
                    # coordinates (same x_t, same sigma), so the difference is the
                    # conditioning effect and not two diverging chains.
                    _den_b0 = atom_coords_denoised
                    _last = {}

                    def _den_a(x_a, _last=_last):
                        out, _ = self.preconditioned_network_forward(
                            x_a,
                            t_hat,
                            training=False,
                            network_condition_kwargs=dict(
                                multiplicity=multiplicity,
                                model_cache=_ct_cache,
                                **_ct["kwargs"],
                            ),
                        )
                        _last["den_a"] = out
                        return out

                    _w = _ct_mod.window_weight(
                        t_hat, _ct["cfg"]["w"], _ct["cfg"]["sigma_min"], _ct["cfg"]["sigma_max"]
                    )
                    atom_coords_denoised, _delta = _ct_mod.guide(
                        atom_coords_noisy, _den_b0, _den_a,
                        _ct["idx_b"], _ct["idx_a"], _ct["n_a"], _w,
                        remove_mean=_ct["cfg"]["remove_mean"],
                    )
                    if _ct_log is not None:
                        _ct_log.add(step_idx, t_hat, _den_b0, _last["den_a"])

                if steering_args["fk_steering"] and (
                    (
                        step_idx % steering_args["fk_resampling_interval"] == 0
                        and noise_var > 0
                    )
                    or step_idx == num_sampling_steps - 1
                ):
                    # Compute energy of x_0 prediction"""

D4_OLD = """        return dict(sample_atom_coords=atom_coords, diff_token_repr=token_repr)

    def loss_weight(self, sigma):"""

D4_NEW = """        if _ct_log is not None:
            os.makedirs(_ct["cfg"]["log_dir"], exist_ok=True)
            _ct_log.write(
                os.path.join(_ct["cfg"]["log_dir"], f"{_ct['rid']}.npz"),
                _ct["idx_b"], _ct["idx_a"],
            )
        return dict(sample_atom_coords=atom_coords, diff_token_repr=token_repr)

    def loss_weight(self, sigma):"""

EDITS = [
    ("model.py: stash the partner context before the structure module", MODEL, M1_OLD, M1_NEW),
    ("model.py: the _ct_load / _ct_context methods", MODEL, M2_OLD, M2_NEW),
    ("diffusion.py: _contrast_module path-loader", DIFF, D1_OLD, D1_NEW),
    ("diffusion.py: read-and-clear the context per sample() call", DIFF, D2_OLD, D2_NEW),
    ("diffusion.py: guidance after the denoiser call", DIFF, D3_OLD, D3_NEW),
    ("diffusion.py: write the pilot log", DIFF, D4_OLD, D4_NEW),
]


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    root = sys.argv[1]
    check_only = "--check" in sys.argv[2:]

    srcs = {}
    for rel in (MODEL, DIFF):
        p = os.path.join(root, rel)
        if not os.path.exists(p):
            print(f"!! no {p}")
            return 1
        with open(p, encoding="utf-8") as fh:
            srcs[rel] = fh.read()

    if "_ct_context" in srcs[MODEL] and "_contrast_module" in srcs[DIFF]:
        print("== already applied")
        return 0
    if "BOLTZ_KEYED_NOISE" not in srcs[DIFF]:
        print("!! the keyed-noise patch is not applied; contrast guidance depends on it")
        return 1

    # Every anchor must match EXACTLY ONCE, in every file, before any write.
    for label, rel, old, _new in EDITS:
        n = srcs[rel].count(old)
        if n != 1:
            print(f"!! anchor for {label!r} matched {n} times in {rel}, expected exactly 1")
            print(f"!! first line of the anchor: {old.splitlines()[0]!r}")
            return 1
    print(f"== all {len(EDITS)} anchors matched exactly once")
    if check_only:
        print("== --check given, nothing written")
        return 0

    for label, rel, old, new in EDITS:
        srcs[rel] = srcs[rel].replace(old, new, 1)
        print(f"   applied: {label}")
    for rel, text in srcs.items():
        with open(os.path.join(root, rel), "w", encoding="utf-8") as fh:
            fh.write(text)
        print(f"== wrote {os.path.join(root, rel)}")
    print("== declare the state:")
    print("     git -C boltz-src diff > patches/boltz-src-with-contrast.expected.diff")
    print("   then add the matching elif to scripts/ls6_unfrozen.slurm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
