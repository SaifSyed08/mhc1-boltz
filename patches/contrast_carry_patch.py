#!/usr/bin/env python3
"""Plumb rigid-motion removal and phosphate carry into contrast guidance.

    python3 patches/contrast_carry_patch.py <repo_root>         # apply
    python3 patches/contrast_carry_patch.py <repo_root> --check # report only

Env-gated and INERT by default (BOLTZ_CONTRAST_REMOVE_RIGID / BOLTZ_CONTRAST_CARRY unset).
The numerics live in src/contrast_guidance.py (tests/test_contrast_rigid_carry.py). This
patch only passes two extra arguments to guide() and builds the carry map from the
record's own features once per sample() call. REQUIRES the contrast and bond-projection
patches (it anchors on both).
"""
from __future__ import annotations

import os
import sys

DIFF = os.path.join("boltz-src", "src", "boltz", "model", "modules", "diffusion.py")

X_OLD = """                _ct_log = _ct_mod.StepLog(_ct["cfg"]["log_every"])
        # LOCAL PATCH (bond projection). Derived per call from THIS record's features."""
X_NEW = """                _ct_log = _ct_mod.StepLog(_ct["cfg"]["log_every"])
        # LOCAL PATCH (contrast extras): rigid-motion removal and phosphate carry, both off
        # unless named in the environment. Derived per call from THIS record's features.
        _ct_x = {"rigid": False, "carry": None}
        if _ct is not None:
            _ct_x = _ct_mod.extras_from_env(network_condition_kwargs["feats"], _ct["idx_b"])
        # LOCAL PATCH (bond projection). Derived per call from THIS record's features."""

Y_OLD = """                        _ct["idx_b"], _ct["idx_a"], _ct["n_a"], _w,
                        remove_mean=_ct["cfg"]["remove_mean"],
                    )"""
Y_NEW = """                        _ct["idx_b"], _ct["idx_a"], _ct["n_a"], _w,
                        remove_mean=_ct["cfg"]["remove_mean"],
                        remove_rigid=_ct_x["rigid"], carry=_ct_x["carry"],
                    )"""

EDITS = [("diffusion.py: extras derived per call", X_OLD, X_NEW),
         ("diffusion.py: extras passed to guide()", Y_OLD, Y_NEW)]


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
    src = open(path, encoding="utf-8").read()
    if "_ct_x" in src:
        print("== already applied")
        return 0
    if "_contrast_module" not in src or "_bond_module" not in src:
        print("!! the contrast and bond-projection patches must both be applied first")
        return 1
    for label, old, _new in EDITS:
        n = src.count(old)
        if n != 1:
            print(f"!! anchor for {label!r} matched {n} times, expected exactly 1")
            return 1
    print(f"== all {len(EDITS)} anchors matched exactly once")
    if check_only:
        print("== --check given, nothing written")
        return 0
    for label, old, new in EDITS:
        src = src.replace(old, new, 1)
        print(f"   applied: {label}")
    open(path, "w", encoding="utf-8").write(src)
    print(f"== wrote {path}")
    print("== declare the state:  git -C boltz-src diff > patches/boltz-src-with-carry.expected.diff")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
