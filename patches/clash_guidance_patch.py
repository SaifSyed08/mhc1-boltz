#!/usr/bin/env python3
"""Apply clash-clearance guidance to a boltz-src checkout already carrying the
bond-projection patch.

    python3 patches/clash_guidance_patch.py <repo_root>         # apply
    python3 patches/clash_guidance_patch.py <repo_root> --check # report only

Env-gated and INERT by default: with `BOLTZ_CLASH_GUIDANCE_W` unset (or 0) the
sampler takes exactly the same path as the bondproj state alone, so declaring
this state changes no other job. The numerics live in `src/clash_guidance.py`,
unit-tested with mutants; this patch only plumbs it into `AtomDiffusion.sample()`:

  * once per call, derive the known phosphosite's P/O1P/O2P/O3P atom indices and
    every other real atom's indices from the record's own features
    (`clash_atoms_from_feats`, `BOLTZ_CLASH_GUIDANCE_SITE` picks which
    phosphorylated residue in peptide-chain order, 0-indexed);
  * at every step whose noise level is within [BOLTZ_CLASH_GUIDANCE_SIGMA_MIN,
    BOLTZ_CLASH_GUIDANCE_SIGMA_MAX], nudge the denoised prediction by
    `w * grad(soft_clearance)`, as its own sibling check immediately BEFORE
    bond projection's `if _bp is not None...` gate -- not nested inside it.
    Ordering still matters (`reports/PLAN_clash_guidance_pilot.md` explains
    why bond projection must see the nudged coordinates, not the other way
    around), but the gate must not: an earlier version of this patch anchored
    one block deeper, inside bond_projection's own gate, which silently made
    clash guidance fire only when bond_projection was ALSO separately turned
    on via its own env var -- found and fixed 2026-12-27 as a direct result
    of state_restraint_patch.py's identical mistake catching itself on a real
    LS6 smoke test (job 3718881: "nudged 0 steps" in every arm, because that
    run never enabled bond_projection) before clash guidance's own first GPU
    run could repeat it.

REQUIRES the bond-projection patch already applied (it anchors on that
patch's own per-step gate line, deliberately, to make the ordering explicit
rather than rely on patch-application order). REQUIRES BOLTZ_KEYED_NOISE=1 for the
same reason contrast guidance does (comparing guided vs unguided across
different noise draws would not isolate the guidance effect) -- raises its
own ValueError when `_cg_cfg["on"]` and `self._keyed_on` is false, mirroring
contrast guidance's D2_NEW check rather than relying on it (an earlier version
of this docstring claimed the contrast/bondproj chain enforced this for a pure
clash-guidance run; it does not -- contrast's own check is nested inside
`if _ct is not None`, which is contrast guidance's own pairing state and is
never set in a clash-only run; independent audit, 2026-12-27). Refuses
fk_steering (same reason as the other two).
"""

from __future__ import annotations

import os
import sys

DIFF = os.path.join("boltz-src", "src", "boltz", "model", "modules", "diffusion.py")

G1_OLD = "def _bond_module():"
G1_NEW = '''def _clash_module():
    """Import src/clash_guidance.py by path (repo root is five levels above)."""
    global _CLASH_MOD
    try:
        return _CLASH_MOD
    except NameError:
        pass
    import importlib.util as _ilu

    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", "..", "..", "..", ".."))
    path = os.path.join(root, "src", "clash_guidance.py")
    if not os.path.exists(path):
        raise FileNotFoundError(f"clash guidance needs {path}, which is missing")
    spec = _ilu.spec_from_file_location("clash_guidance", path)
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _CLASH_MOD = mod
    return mod


def _bond_module():'''

# Setup: derive atom indices once per sample() call, right after bond_projection's
# own setup prints its banner. Anchored on that EXACT printed block (not a
# paraphrase) so this patch can only apply to a file where bond_projection's
# patch already ran, and so there is no ambiguity about where this sits
# relative to it.
G2_OLD = """            print(
                "[bondproj] mode=%s sigma<=%g iters=%d bonds: %s" % (
                    _bp_cfg["mode"], _bp_cfg["sigma_max"], _bp_cfg["iters"],
                    {c: int(v[0].size) for c, v in _bp["bonds"].items()},
                ),
                flush=True,
            )
        if self._keyed_on and steering_args["fk_steering"]:"""
G2_NEW = """            print(
                "[bondproj] mode=%s sigma<=%g iters=%d bonds: %s" % (
                    _bp_cfg["mode"], _bp_cfg["sigma_max"], _bp_cfg["iters"],
                    {c: int(v[0].size) for c, v in _bp["bonds"].items()},
                ),
                flush=True,
            )
        # LOCAL PATCH (clash guidance). Derived per call from THIS record's features.
        _cg = None
        _cg_stats = None
        _cgm = _clash_module()
        _cg_cfg = _cgm.config_from_env()
        if _cg_cfg["on"]:
            if not self._keyed_on:
                raise ValueError(
                    "clash guidance requires BOLTZ_KEYED_NOISE=1: on unmatched noise "
                    "a w-sweep would compare different noise draws, not different "
                    "guidance strength"
                )
            if steering_args["fk_steering"]:
                raise ValueError("clash guidance does not support fk_steering")
            _phos_idx, _other_idx, _cg_meta = _cgm.clash_atoms_from_feats(
                network_condition_kwargs["feats"], _cg_cfg["site_ordinal"],
                pep_asym_hint=_cg_cfg["pep_asym_hint"], context="clash guidance",
            )
            _cg = dict(cfg=_cg_cfg, phos_idx=_phos_idx, other_idx=_other_idx, meta=_cg_meta)
            _cg_stats = dict(steps=0, last_clearance=None)
            print(f"[clashguid] w={_cg_cfg['w']} tau={_cg_cfg['tau']} "
                  f"site_ordinal={_cg_cfg['site_ordinal']} -> {_cg_meta} "
                  f"({len(_phos_idx)} phospho atoms, {len(_other_idx)} other)", flush=True)
        if self._keyed_on and steering_args["fk_steering"]:"""

# Per-step: a SIBLING of bond_projection's own per-step gate, immediately
# before it -- NOT nested inside it (see the docstring above: the previous
# version anchored one block deeper, inside bond_projection's `if`, which
# silently made this guidance depend on bond_projection being separately
# turned on). Anchoring on the gate line itself still keeps the nudge
# applied to atom_coords_denoised before bond_projection cleans it up, same
# as before, but now independent of whether bond_projection's block runs.
G3_OLD = """                if _bp is not None and float(t_hat) <= _bp["cfg"]["sigma_max"]:"""
G3_NEW = """                if _cg is not None and (
                    _cg["cfg"]["sigma_min"] <= float(t_hat) <= _cg["cfg"]["sigma_max"]
                ):
                    _grad, _clear = _cgm.clash_guidance_term(
                        atom_coords_denoised[:, _cg["phos_idx"], :],
                        atom_coords_denoised[:, _cg["other_idx"], :],
                        _cg["cfg"]["tau"],
                    )
                    atom_coords_denoised = atom_coords_denoised.clone()
                    atom_coords_denoised[:, _cg["phos_idx"], :] += _cg["cfg"]["w"] * _grad
                    _cg_stats["steps"] += 1
                    _cg_stats["last_clearance"] = float(_clear.mean())
                if _bp is not None and float(t_hat) <= _bp["cfg"]["sigma_max"]:"""

# Final report, placed next to bond_projection's own, same style.
G4_OLD = """        if _bp_stats is not None:
            print(
                "[bondproj] %s: projected %d steps; C-N bonds outside the 1.20-1.45 gate per "
"""
G4_NEW = """        if _cg_stats is not None:
            print(
                "[clashguid] %s: nudged %d steps; soft-clearance (mean over multiplicity) "
                "at the last nudged step: %.3f A" % (
                    (_ct or {}).get("rid", "?"), _cg_stats["steps"],
                    -1.0 if _cg_stats["last_clearance"] is None else _cg_stats["last_clearance"],
                ),
                flush=True,
            )
        if _bp_stats is not None:
            print(
                "[bondproj] %s: projected %d steps; C-N bonds outside the 1.20-1.45 gate per "
"""

EDITS = [
    ("diffusion.py: _clash_module path-loader", G1_OLD, G1_NEW),
    ("diffusion.py: derive phospho/other atom indices per call", G2_OLD, G2_NEW),
    ("diffusion.py: nudge BEFORE bond projection's cleanup, same step", G3_OLD, G3_NEW),
    ("diffusion.py: final report", G4_OLD, G4_NEW),
]


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    root = sys.argv[1]
    check_only = "--check" in sys.argv[2:]
    path = os.path.join(root, DIFF)
    if not os.path.exists(path):
        print(f"!! no {path}")
        return 1
    with open(path, encoding="utf-8") as fh:
        src = fh.read()
    if "_clash_module" in src:
        print("== already applied")
        return 0
    if "_bond_module" not in src:
        print("!! the bond-projection patch is not applied; this patch anchors on it")
        return 1

    for label, old, _new in EDITS:
        n = src.count(old)
        if n != 1:
            print(f"!! anchor for {label!r} matched {n} times, expected exactly 1")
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
    print("== declare the state:")
    print("     git -C boltz-src diff > patches/boltz-src-with-clashguid.expected.diff")
    print("   then add the matching elif to scripts/ls6_unfrozen.slurm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
