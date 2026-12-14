#!/usr/bin/env python3
"""Apply explicit covalent-bond projection to a boltz-src checkout.

    python3 patches/bond_projection_patch.py <repo_root>         # apply
    python3 patches/bond_projection_patch.py <repo_root> --check # report only

Env-gated and INERT by default: with `BOLTZ_BOND_PROJECT` unset (or off) the sampler
takes exactly the upstream code path, so declaring this state changes no other job.
The numerics live in `src/bond_projection.py`, unit-tested with mutants; this patch
only plumbs it into `AtomDiffusion.sample()`:

  * once per call, derive the C(i)-N(i+1) (and optionally N-CA, CA-C) atom pairs from
    the record's own features;
  * at every step whose noise level is <= BOLTZ_BOND_SIGMA_MAX, project the denoised
    prediction onto the bond bands, after any guidance and before the update;
  * at the end, print what it did: steps projected, and the mean number of C-N bonds
    outside the validity gate in the prediction BEFORE projection on the last step
    (what the model alone produced) and after.

REQUIRES the contrast-guidance patch (it anchors on its blocks). REFUSES fk_steering.
Requires an explicit sigma window: the window is a decision, not a default.
"""

from __future__ import annotations

import os
import sys

DIFF = os.path.join("boltz-src", "src", "boltz", "model", "modules", "diffusion.py")

B1_OLD = "def _contrast_module():"
B1_NEW = '''def _bond_module():
    """Import src/bond_projection.py by path (repo root is five levels above)."""
    global _BOND_MOD
    try:
        return _BOND_MOD
    except NameError:
        pass
    import importlib.util as _ilu

    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.abspath(os.path.join(here, "..", "..", "..", "..", ".."))
    path = os.path.join(root, "src", "bond_projection.py")
    if not os.path.exists(path):
        raise FileNotFoundError(f"bond projection needs {path}, which is missing")
    spec = _ilu.spec_from_file_location("bond_projection", path)
    mod = _ilu.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _BOND_MOD = mod
    return mod


def _contrast_module():'''

B2_OLD = """                _ct_log = _ct_mod.StepLog(_ct["cfg"]["log_every"])
        if self._keyed_on and steering_args["fk_steering"]:"""
B2_NEW = """                _ct_log = _ct_mod.StepLog(_ct["cfg"]["log_every"])
        # LOCAL PATCH (bond projection). Derived per call from THIS record's features.
        _bp = None
        _bp_stats = None
        _bpm = _bond_module()
        _bp_cfg = _bpm.config_from_env()
        if _bp_cfg is not None:
            if steering_args["fk_steering"]:
                raise ValueError("bond projection does not support fk_steering")
            _bp = dict(
                cfg=_bp_cfg,
                bonds=_bpm.bonds_from_feats(
                    network_condition_kwargs["feats"], _bp_cfg["classes"],
                    context="bond projection",
                ),
            )
            _bp_stats = dict(steps=0, last_before=None, last_after=None, max_disp=0.0)
            print(
                "[bondproj] mode=%s sigma<=%g iters=%d bonds: %s" % (
                    _bp_cfg["mode"], _bp_cfg["sigma_max"], _bp_cfg["iters"],
                    {c: int(v[0].size) for c, v in _bp["bonds"].items()},
                ),
                flush=True,
            )
        if self._keyed_on and steering_args["fk_steering"]:"""

B3_OLD = """                if steering_args["fk_steering"] and (
                    (
                        step_idx % steering_args["fk_resampling_interval"] == 0
                        and noise_var > 0
                    )
                    or step_idx == num_sampling_steps - 1
                ):
                    # Compute energy of x_0 prediction"""
B3_BLOCK = """                if _bp is not None and float(t_hat) <= _bp["cfg"]["sigma_max"]:
                    # Project the (possibly guided) denoised prediction onto the bond
                    # bands. A bond already inside its band is untouched bit-for-bit.
                    _vb = _bpm.violations(atom_coords_denoised, _bp["bonds"]).float().mean()
                    atom_coords_denoised, _st = _bpm.project(
                        atom_coords_denoised, _bp["bonds"],
                        _bp["cfg"]["classes"], _bp["cfg"]["iters"],
                    )
                    _va = _bpm.violations(atom_coords_denoised, _bp["bonds"]).float().mean()
                    _bp_stats["steps"] += 1
                    _bp_stats["last_before"] = float(_vb)
                    _bp_stats["last_after"] = float(_va)
                    _bp_stats["max_disp"] = max(_bp_stats["max_disp"], _st["max_disp"])

"""
B3_NEW = B3_BLOCK + B3_OLD

B4_OLD = """        if _ct_log is not None:
            os.makedirs(_ct["cfg"]["log_dir"], exist_ok=True)"""
B4_NEW = """        if _bp_stats is not None:
            print(
                "[bondproj] %s: projected %d steps; C-N bonds outside the 1.20-1.45 gate per "
                "sample at the last projected step: before %.2f, after %.2f; max single-step "
                "displacement %.3f A" % (
                    (_ct or {}).get("rid", "?"), _bp_stats["steps"],
                    -1.0 if _bp_stats["last_before"] is None else _bp_stats["last_before"],
                    -1.0 if _bp_stats["last_after"] is None else _bp_stats["last_after"],
                    _bp_stats["max_disp"],
                ),
                flush=True,
            )
        if _ct_log is not None:
            os.makedirs(_ct["cfg"]["log_dir"], exist_ok=True)"""

EDITS = [
    ("diffusion.py: _bond_module path-loader", B1_OLD, B1_NEW),
    ("diffusion.py: per-call bond derivation and banner", B2_OLD, B2_NEW),
    ("diffusion.py: projection after guidance, before the update", B3_OLD, B3_NEW),
    ("diffusion.py: end-of-call statistics", B4_OLD, B4_NEW),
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
    if "_bond_module" in src:
        print("== already applied")
        return 0
    if "_contrast_module" not in src:
        print("!! the contrast-guidance patch is not applied; this patch anchors on it")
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
    print("     git -C boltz-src diff > patches/boltz-src-with-bondproj.expected.diff")
    print("   then add the matching elif to scripts/ls6_unfrozen.slurm")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
