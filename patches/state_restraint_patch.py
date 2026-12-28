#!/usr/bin/env python3
"""Apply the P4-P5/P4-P7 state-defining distance restraints to a boltz-src
checkout already carrying the bond-projection patch.

    python3 patches/state_restraint_patch.py <repo_root>         # apply
    python3 patches/state_restraint_patch.py <repo_root> --check # report only

Env-gated and INERT by default: with neither BOLTZ_RESTRAINT_P4P5_TARGET nor
BOLTZ_RESTRAINT_P4P7_TARGET set, the sampler takes exactly the same path as
the bondproj state alone. The numerics live in `src/state_restraint.py`,
unit-tested with mutants and independently audited clean (reports/
LEDGER_every_direction.md, 2026-12-27); this patch only plumbs it into
`AtomDiffusion.sample()`, mirroring `patches/clash_guidance_patch.py`'s
structure and reasoning exactly:

  * once per call, derive the actual atom indices for whichever restraint(s)
    are on from the record's own features (`p4_p5_restraint_atoms_from_feats`,
    `p4_p7_restraint_atoms_from_feats`), using BOLTZ_RESTRAINT_PEP_ASYM (the
    peptide chain's asym_id -- REQUIRED, never inferred, same reason
    `state_restraint.py`'s own functions refuse to infer it: there is no
    phosphate to key off on the unphosphorylated pilot arms);
  * at every step whose noise level is within each restraint's own
    [..._SIGMA_MIN, ..._SIGMA_MAX], nudge the denoised prediction by
    `w * (-grad)` (DESCENT on the restraint energy -- `pair_distance_
    restraint_term` returns the energy gradient, so the step SUBTRACTS it,
    unlike clash guidance's soft_clearance ASCENT, which adds; getting this
    sign backwards would push distances away from target instead of toward
    it, so a property test in tests/test_state_restraint.py checks the
    direction directly and a mutant proves it would be caught), as its OWN
    sibling check immediately BEFORE bond projection's `if _bp is not
    None...` gate -- not nested inside it. An earlier version of this patch
    anchored one block deeper, inside that gate, which silently made the
    restraint fire only when bond_projection was ALSO separately turned on
    via its own env var; a real smoke test on LS6 (job 3718881, 2026-12-27)
    caught this directly -- "nudged 0 steps" in every arm, and arms that
    should have differed by restraint target were bit-identical -- because
    bond_projection was never enabled for that run. clash_guidance_patch.py
    had the identical mis-nesting, caught and fixed the same day as a direct
    consequence (it had not yet reached GPU). Placing the nudge immediately
    before, rather than after, bond projection's gate preserves the original
    intent where bond_projection IS on: the nudge still lands before its
    cleanup, so cleanup sees the nudged coordinates, not the other way
    around; it simply no longer depends on bond_projection being on at all.

Both restraints (P4-P5 salt bridge, P4-P7 Cα span) can be on independently or
together; PLAN_state_defining_distance_restraint.md's 2x2 pilot (arms A/B/C/D)
runs them together, same target "state" each arm.

REQUIRES the bond-projection patch already applied (anchors on its per-step
gate line, deliberately, same reasoning as clash_guidance_patch.py).
REFUSES if the clash-guidance patch is ALSO applied to the same checkout:
both anchor on bond_projection's own pristine setup/per-step text, so after
either patch runs that text is no longer pristine for the other to match --
this is a scoping choice, not a discovered bug, and is not meant to be
worked around by changing anchor order; a checkout needing both at once needs
its own merge, not a silent guess here. REQUIRES BOLTZ_KEYED_NOISE=1, same
reasoning as clash/contrast guidance (comparing restrained vs. unrestrained
across different noise draws would not isolate the restraint effect) --
raises its own ValueError rather than relying on contrast guidance's nested
D2_NEW check (independent audit, 2026-12-27, found that check does not fire
for a clash-only run; the same would be true here). Refuses fk_steering.
"""

from __future__ import annotations

import os
import sys

DIFF = os.path.join("boltz-src", "src", "boltz", "model", "modules", "diffusion.py")

G1_OLD = "def _bond_module():"
G1_NEW = '''def _staterestraint_module():
    """Import src/state_restraint.py by path (repo root is five levels above)."""
    global _SR_MOD
    try:
        return _SR_MOD
    except NameError:
        pass
    import importlib.util as _ilu

    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", "..", "..", "..", ".."))
    path = os.path.join(root, "src", "state_restraint.py")
    if not os.path.exists(path):
        raise FileNotFoundError(f"state restraint needs {path}, which is missing")
    spec = _ilu.spec_from_file_location("state_restraint", path)
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _SR_MOD = mod
    return mod


def _bond_module():'''

# Setup: derive atom indices once per sample() call, right after bond_projection's
# own setup prints its banner -- the SAME anchor clash_guidance_patch.py uses,
# valid here only because this patch REFUSES to apply if clash guidance's patch
# already consumed it (checked in main(), not relied on here).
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
        # LOCAL PATCH (state restraint). Derived per call from THIS record's features.
        _srm = _staterestraint_module()
        _sr_p4p5_cfg = _srm.config_from_env("BOLTZ_RESTRAINT_P4P5")
        _sr_p4p7_cfg = _srm.config_from_env("BOLTZ_RESTRAINT_P4P7")
        _sr_p4p5 = None
        _sr_p4p7 = None
        _sr_stats = None
        if _sr_p4p5_cfg["on"] or _sr_p4p7_cfg["on"]:
            if not self._keyed_on:
                raise ValueError(
                    "state restraint requires BOLTZ_KEYED_NOISE=1: on unmatched "
                    "noise a restraint-on-vs-off comparison would compare different "
                    "noise draws, not different restraint strength"
                )
            if steering_args["fk_steering"]:
                raise ValueError("state restraint does not support fk_steering")
            _pep_asym_txt = os.environ.get("BOLTZ_RESTRAINT_PEP_ASYM")
            if _pep_asym_txt is None:
                raise ValueError(
                    "a state restraint is on but BOLTZ_RESTRAINT_PEP_ASYM is not set "
                    "(the peptide chain's asym_id -- this is never inferred)"
                )
            _pep_asym = int(_pep_asym_txt)
            _sr_stats = {}
            if _sr_p4p5_cfg["on"]:
                _p45_q, _p45_a, _p45_meta = _srm.p4_p5_restraint_atoms_from_feats(
                    network_condition_kwargs["feats"], _pep_asym,
                    context="state restraint P4-P5",
                )
                _sr_p4p5 = dict(cfg=_sr_p4p5_cfg, query=_p45_q, anchor=_p45_a, meta=_p45_meta)
                _sr_stats["p4p5"] = dict(steps=0, last_violation=None)
                print(f"[staterestraint] P4-P5 target={_sr_p4p5_cfg['target']} "
                      f"w={_sr_p4p5_cfg['w']} -> {_p45_meta}", flush=True)
            if _sr_p4p7_cfg["on"]:
                _p47_q, _p47_a, _p47_meta = _srm.p4_p7_restraint_atoms_from_feats(
                    network_condition_kwargs["feats"], _pep_asym,
                    context="state restraint P4-P7",
                )
                _sr_p4p7 = dict(cfg=_sr_p4p7_cfg, query=_p47_q, anchor=_p47_a, meta=_p47_meta)
                _sr_stats["p4p7"] = dict(steps=0, last_violation=None)
                print(f"[staterestraint] P4-P7 target={_sr_p4p7_cfg['target']} "
                      f"w={_sr_p4p7_cfg['w']} -> {_p47_meta}", flush=True)
        if self._keyed_on and steering_args["fk_steering"]:"""

# Per-step: a SIBLING of bond_projection's own per-step gate, immediately
# before it -- NOT nested inside it (see the docstring above: an earlier
# version anchored one block deeper and silently required bond_projection
# to be separately on). The anchor is bond_projection's gate line itself,
# matched once, with these two independent checks inserted ahead of it.
G3_OLD = """                if _bp is not None and float(t_hat) <= _bp["cfg"]["sigma_max"]:"""
G3_NEW = """                if _sr_p4p5 is not None and (
                    _sr_p4p5["cfg"]["sigma_min"] <= float(t_hat) <= _sr_p4p5["cfg"]["sigma_max"]
                ):
                    _grad, _viol = _srm.pair_distance_restraint_term(
                        atom_coords_denoised[:, _sr_p4p5["query"], :],
                        atom_coords_denoised[:, _sr_p4p5["anchor"], :],
                        _sr_p4p5["cfg"]["target"], _sr_p4p5["cfg"]["half_width"],
                    )
                    atom_coords_denoised = atom_coords_denoised.clone()
                    # DESCENT: subtract the energy gradient to pull the distance
                    # toward target (clash guidance's soft_clearance is the
                    # opposite case, an ASCENT term, hence the opposite sign).
                    atom_coords_denoised[:, _sr_p4p5["query"], :] -= _sr_p4p5["cfg"]["w"] * _grad
                    _sr_stats["p4p5"]["steps"] += 1
                    _sr_stats["p4p5"]["last_violation"] = float(_viol.mean())
                if _sr_p4p7 is not None and (
                    _sr_p4p7["cfg"]["sigma_min"] <= float(t_hat) <= _sr_p4p7["cfg"]["sigma_max"]
                ):
                    _grad, _viol = _srm.pair_distance_restraint_term(
                        atom_coords_denoised[:, _sr_p4p7["query"], :],
                        atom_coords_denoised[:, _sr_p4p7["anchor"], :],
                        _sr_p4p7["cfg"]["target"], _sr_p4p7["cfg"]["half_width"],
                    )
                    atom_coords_denoised = atom_coords_denoised.clone()
                    atom_coords_denoised[:, _sr_p4p7["query"], :] -= _sr_p4p7["cfg"]["w"] * _grad
                    _sr_stats["p4p7"]["steps"] += 1
                    _sr_stats["p4p7"]["last_violation"] = float(_viol.mean())
                if _bp is not None and float(t_hat) <= _bp["cfg"]["sigma_max"]:"""

# Final report, placed next to bond_projection's own, same style as clash guidance.
G4_OLD = """        if _bp_stats is not None:
            print(
                "[bondproj] %s: projected %d steps; C-N bonds outside the 1.20-1.45 gate per "
"""
G4_NEW = """        if _sr_stats is not None:
            for _label, _s in _sr_stats.items():
                print(
                    "[staterestraint] %s %s: nudged %d steps; violation (mean over "
                    "multiplicity) at the last nudged step: %.3f A" % (
                        (_ct or {}).get("rid", "?"), _label, _s["steps"],
                        -1.0 if _s["last_violation"] is None else _s["last_violation"],
                    ),
                    flush=True,
                )
        if _bp_stats is not None:
            print(
                "[bondproj] %s: projected %d steps; C-N bonds outside the 1.20-1.45 gate per "
"""

EDITS = [
    ("diffusion.py: _staterestraint_module path-loader", G1_OLD, G1_NEW),
    ("diffusion.py: derive P4-P5/P4-P7 atom indices per call", G2_OLD, G2_NEW),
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
    if "_staterestraint_module" in src:
        print("== already applied")
        return 0
    if "_clash_module" in src:
        print(
            "!! the clash-guidance patch is already applied to this checkout. "
            "Both patches anchor on bond_projection's own pristine setup/per-step "
            "text, so stacking them here is not supported -- use a separate "
            "checkout for state restraint, same as this project already does for "
            "clash guidance's own sandbox."
        )
        return 1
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
    print("     git -C boltz-src diff > patches/boltz-src-with-staterestraint.expected.diff")
    print("   then add the matching elif to scripts/ls6_unfrozen.slurm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
