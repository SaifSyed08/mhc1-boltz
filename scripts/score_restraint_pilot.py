#!/usr/bin/env python3
"""Classify PLAN_state_defining_distance_restraint.md's pilot samples as
7CIQ-like or 7CIR-like -- the "groove-frame RMSD classifier" that plan
refers to, which (checked directly, 2026-12-28: no script by that name
exists anywhere in this repo, on the Mac or on LS6) was never actually
built under a reusable name. What exists, and what this reuses rather
than reimplements, is `structio.py`'s `pep_rmsd_framed` -- the project's
established, self-tested, GROOVE_180-framed peptide-RMSD routine, already
used (via a different loader) by score_phosbench.py/score_state_contrast.py/
cross_error_matrix.py for exactly this kind of cross-truth comparison.

Those three scripts could not be reused AS-IS: their `Rec` class loads a
per-record NPZ dump produced by the custom eval harness's own structure-dump
step (STRUCTURE_DUMP_IDS=all), not the raw per-sample PDB files `boltz
predict --output_format pdb` writes -- which is what this pilot's driver
(scripts/ls6_staterestraint_smoke.slurm and its eventual full-pilot sibling)
actually produces. Rather than route the pilot through that harness, or
duplicate `structio.py`'s already-audited Kabsch/RMSD math, this script is a
thin adapter: locate PDBs, call `structio.read_ca` + `pep_rmsd_framed`
directly, classify by argmin.

CLASSIFICATION: for each sample, compute peptide CA RMSD against BOTH 7CIQ's
and 7CIR's own peptide, superposed in the shared 180-CA groove frame (alpha1+
alpha2). Whichever is smaller decides the label. This is the same method
`RESULT_the_predictions_collapse_onto_one_state.md`'s cross-error matrix uses,
applied per-sample rather than averaged, because the plan's own criterion 1
("X/N land 7CIR-like") is a COUNT across samples, not a mean distance.

Usage:
    python3 scripts/score_restraint_pilot.py --root runs/staterestraint_pilot \\
        --arms A B C D --crystal-a data/7ciq.cif --crystal-b data/7cir.cif
    python3 scripts/score_restraint_pilot.py --self-test
"""
from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from structio import GROOVE_180, pep_rmsd_framed, read_ca  # noqa: E402


def classify_arm(arm_dir: str, truth_a: dict, truth_b: dict,
                 mhc_chain: str = "A", pep_chain: str = "C") -> list[dict]:
    """One row per sample PDB under arm_dir: rmsd to each truth, and the label."""
    pdbs = sorted(glob.glob(f"{arm_dir}/boltz_results_*/predictions/*/*.pdb"))
    if not pdbs:
        raise RuntimeError(f"no sample PDBs found under {arm_dir}")
    rows = []
    for p in pdbs:
        sample = read_ca(p)
        r_a, nf_a, np_a = pep_rmsd_framed(sample, truth_a, frame_len=GROOVE_180,
                                          mhc_chain=mhc_chain, pep_chain=pep_chain)
        r_b, nf_b, np_b = pep_rmsd_framed(sample, truth_b, frame_len=GROOVE_180,
                                          mhc_chain=mhc_chain, pep_chain=pep_chain)
        if nf_a != nf_b or np_a != np_b:
            raise RuntimeError(
                f"{p}: frame/peptide CA count differs by truth ({nf_a},{np_a}) vs "
                f"({nf_b},{np_b}) -- the two truths disagree on what's shared with "
                f"this sample, which should not happen for a matched pair"
            )
        rows.append({
            "path": p,
            "rmsd_7ciq": r_a, "rmsd_7cir": r_b,
            "n_frame_ca": nf_a, "n_pep_ca": np_a,
            "label": "7cir-like" if r_b < r_a else "7ciq-like",
        })
    return rows


def summarize(rows: list[dict]) -> str:
    n = len(rows)
    n_cir = sum(1 for r in rows if r["label"] == "7cir-like")
    return f"{n_cir}/{n} 7CIR-like"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root")
    ap.add_argument("--arms", nargs="+")
    ap.add_argument("--crystal-a", default="data/7ciq.cif")
    ap.add_argument("--crystal-b", default="data/7cir.cif")
    ap.add_argument("--mhc-chain", default="A")
    ap.add_argument("--pep-chain", default="C")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        return 0 if _self_test() else 1

    if not args.root or not args.arms:
        ap.error("--root and --arms are required unless --self-test is given")

    truth_a = read_ca(args.crystal_a)
    truth_b = read_ca(args.crystal_b)
    print(f"truth A: {args.crystal_a}  truth B: {args.crystal_b}")
    for arm in args.arms:
        arm_dir = f"{args.root}/{arm}"
        rows = classify_arm(arm_dir, truth_a, truth_b,
                            mhc_chain=args.mhc_chain, pep_chain=args.pep_chain)
        print(f"arm {arm}: {summarize(rows)}")
        for r in rows:
            print(f"    {r['path']}: rmsd_7ciq={r['rmsd_7ciq']:.3f} "
                  f"rmsd_7cir={r['rmsd_7cir']:.3f} -> {r['label']}")
    return 0


def _self_test() -> bool:
    """Synthetic structures with KNOWN classification, plus a deliberate mutant
    to prove the argmin direction is actually checked, not just that the code
    runs (this project's standing mutation-testing convention)."""
    import numpy as np

    rng = np.random.default_rng(0)
    mhc = {i: rng.normal(size=3) * 10 for i in range(1, 276)}
    pep_a = {i: rng.normal(size=3) for i in range(1, 11)}
    # pep_b is pep_a with position 4 moved 5 A away -- a clear, unambiguous
    # difference neither RMSD should be able to confuse at this magnitude.
    pep_b = dict(pep_a)
    pep_b[4] = pep_a[4] + np.array([5.0, 0.0, 0.0])

    def rigid(d, rot_axis_z, shift):
        th = rot_axis_z
        rot = np.array([[np.cos(th), -np.sin(th), 0],
                         [np.sin(th), np.cos(th), 0], [0, 0, 1]])
        return {k: v @ rot.T + shift for k, v in d.items()}

    truth_a = {"A": mhc, "C": pep_a}
    truth_b = {"A": rigid(mhc, 0.3, np.array([2.0, -1.0, 0.0])),
               "C": rigid(pep_b, 0.3, np.array([2.0, -1.0, 0.0]))}

    # Sample 1: an exact (rigidly moved) copy of A's own pose -> must read as
    # closer to A than to B.
    sample_a_like = {"A": rigid(mhc, 1.1, np.array([-3.0, 4.0, 1.0])),
                      "C": rigid(pep_a, 1.1, np.array([-3.0, 4.0, 1.0]))}
    # Sample 2: an exact (rigidly moved) copy of B's own (pre-transform) pose.
    sample_b_like = {"A": rigid(mhc, -0.6, np.array([1.0, 1.0, -2.0])),
                      "C": rigid(pep_b, -0.6, np.array([1.0, 1.0, -2.0]))}

    def label(sample):
        r_a, _, _ = pep_rmsd_framed(sample, truth_a, frame_len=GROOVE_180)
        r_b, _, _ = pep_rmsd_framed(sample, truth_b, frame_len=GROOVE_180)
        return "7cir-like" if r_b < r_a else "7ciq-like", r_a, r_b

    lab1, ra1, rb1 = label(sample_a_like)
    lab2, ra2, rb2 = label(sample_b_like)
    ok = True
    if lab1 != "7ciq-like":
        print(f"!! sample built as A-like classified as {lab1} (ra={ra1:.3f} rb={rb1:.3f})")
        ok = False
    if lab2 != "7cir-like":
        print(f"!! sample built as B-like classified as {lab2} (ra={ra2:.3f} rb={rb2:.3f})")
        ok = False
    if ra1 >= rb1:
        print(f"!! A-like sample should have ra < rb, got ra={ra1:.3f} rb={rb1:.3f}")
        ok = False
    if rb2 >= ra2:
        print(f"!! B-like sample should have rb < ra, got ra={ra2:.3f} rb={rb2:.3f}")
        ok = False

    # MUTANT: a reversed classification rule must get BOTH samples wrong, so
    # a test that only checked "runs without error" could not pass this file.
    def mutant_label(sample):
        r_a, _, _ = pep_rmsd_framed(sample, truth_a, frame_len=GROOVE_180)
        r_b, _, _ = pep_rmsd_framed(sample, truth_b, frame_len=GROOVE_180)
        return "7cir-like" if r_a < r_b else "7ciq-like"  # deliberately backwards

    m1, m2 = mutant_label(sample_a_like), mutant_label(sample_b_like)
    if m1 == "7ciq-like" or m2 == "7cir-like":
        print("!! mutant (reversed argmin) was not caught by these two samples")
        ok = False

    if ok:
        print(f"self-test passed: A-like ra={ra1:.3f} rb={rb1:.3f}; "
              f"B-like ra={ra2:.3f} rb={rb2:.3f}; mutant correctly reversed both")
    return ok


if __name__ == "__main__":
    raise SystemExit(main())
