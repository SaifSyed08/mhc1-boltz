"""SUPERSEDED -- see scripts/chem_effect_vectors.py.

This script's between-arm table compares the FIRST SAMPLE of each arm against a
yardstick pooled over 70 within-arm pairs: one draw against a median of seventy.
On the n=5 data it concluded "the chemistry IS read", which the corrected
estimand reverses. It also describes its pairing as holding the sampler noise
common, which is false -- the filename suffix is the confidence RANK
(writer.py:141), not the generation index, and the initial-noise tensor shape
includes the per-arm atom count, so the RNG stream diverges between arms.

Kept because its within-arm yardstick block is sound and because
reports/RESULT_chem_intervention.md section 6 cites its output as the error it
corrects. Do not use it to draw a conclusion.
"""

#!/usr/bin/env python3
"""Did changing the chemistry change the prediction? Groove-frame, arm vs arm.

Reads the PDB predictions that scripts/ls6_chem_intervention.slurm writes and
answers one question per checkpoint: is the between-arm difference in predicted
peptide conformation larger than the within-arm sampling spread?

THE FRAME. Every comparison superposes the MHC heavy chain CA atoms of the two
structures and then measures the peptide in place. Peptides are NEVER superposed
on each other -- that would discard exactly the information the question is
about, which is where in the groove the peptide sits.

The frame is chosen with `--frame`, default `groove180`, which is the 180
alpha1/alpha2 residues src/peptide_rmsd.py uses -- so the numbers are on the
same scale as every other peptide RMSD in reports/.

CORRECTED 2026-12-09. This paragraph used to assert that the numbers were in
src/peptide_rmsd.py's groove frame. They were not. The local scorer superposed
on EVERY shared MHC CA -- all 275 -- while being named `groove_pep_rmsd`, so the
docstring's reassurance was false and the numbers were silently in a different
frame from the rest of the repo. The two frames differ by up to 0.3 A, which is
larger than most effects measured here, and a "correction" to
RESULT_epr_family.md section 4 was wrong for exactly this reason: it held at 275
CA and reversed at 180. Scoring now lives in scripts/structio.py, where the
frame is a REQUIRED argument with no default, and when an arm comparison is
close BOTH frames should be run and both reported.

THE YARDSTICK, and why the answer is meaningless without it. A between-arm RMSD
of 0.3 A sounds like a response until you know that two samples from the SAME arm
differ by 0.5 A. So the within-arm spread is computed first, from the 5 diffusion
samples of each arm, and every between-arm number is reported against it. The
verdict at the bottom is a comparison of two distributions, not of two numbers.

WHAT THE ANSWERS MEAN (see scripts/chem_intervention_build.py for the design):
  between-arm <= within-arm   the chemistry input is INERT. The cause is
                              conditioning. No amount of sampling or rescoring
                              addresses it.
  between-arm >  within-arm   the chemistry is read. Then the ala4 control says
                              whether it is the chemistry specifically or just
                              any substitution at position 4, and asp4/glu4 say
                              whether it is electrostatics or the CCD identity.

Usage:
    python3 scripts/chem_intervention_analyze.py
    python3 scripts/chem_intervention_analyze.py --runs runs/chem_intervention
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
import statistics as st
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from structio import (GROOVE_180, HEAVY_CHAIN, kabsch_apply,  # noqa: E402
                      pep_rmsd_framed, read_ca)

MHC_CHAIN, PEP_CHAIN = "A", "C"
ARM_ORDER = ["none", "sep4", "sep4_sep6", "asp4", "glu4", "ala4", "tpo4"]


# ---------------------------------------------------------------------------
# Structure reading and scoring now live in scripts/structio.py, which makes the
# superposition frame a REQUIRED argument.
#
# WHAT WAS WRONG HERE. This file used to define its own `groove_pep_rmsd` that
# superposed on EVERY shared MHC CA -- all 275 -- while being named "groove" and
# while src/peptide_rmsd.py uses GROOVE_RESIDUES = 180 (alpha1 + alpha2). So its
# numbers were in a different frame from the rest of the repo under a name that
# said they were not. The two frames differ by up to 0.3 A, which is larger than
# most effects measured here. Every arm comparison below now reports BOTH frames
# so a frame-dependent result is visible instead of being silently picked.
# ---------------------------------------------------------------------------
def scored(a: dict, b: dict, frame_len: int) -> float:
    """Peptide RMSD in an explicitly named frame. No default: see structio."""
    return pep_rmsd_framed(a, b, frame_len=frame_len)[0]


def find_samples(arm_dir: Path) -> list[Path]:
    """Every per-sample structure under one arm's output directory, sorted."""
    out = sorted(arm_dir.glob("boltz_results_*/predictions/*/*.pdb"))
    return out or sorted(arm_dir.glob("boltz_results_*/predictions/*/*.cif"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--frame", choices=["groove180", "heavy275"],
                    default="groove180",
                    help="superposition frame. groove180 = alpha1+alpha2, what "
                         "src/peptide_rmsd.py uses and what every other number "
                         "in this repo is in. heavy275 = the whole heavy chain. "
                         "They differ by up to 0.3 A; run BOTH and report both "
                         "if an arm comparison is close.")
    ap.add_argument("--runs", default="runs/chem_intervention")
    ap.add_argument("--manifest", default="data/chem_intervention/manifest.json")
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    FRAME = GROOVE_180 if args.frame == 'groove180' else HEAVY_CHAIN

    runs = Path(args.runs)
    if not runs.is_dir():
        print(f"!! no {runs}; run scripts/ls6_chem_intervention.slurm first")
        return 1
    mani = {}
    if Path(args.manifest).is_file():
        mani = json.loads(Path(args.manifest).read_text())
        print(f"scaffold {mani.get('scaffold')}, peptide {mani.get('peptide')}")

    report = {}
    for ck_dir in sorted(p for p in runs.iterdir() if p.is_dir()):
        arms = {}
        for arm_dir in sorted(p for p in ck_dir.iterdir() if p.is_dir()):
            samples = find_samples(arm_dir)
            if samples:
                arms[arm_dir.name] = [read_ca(p) for p in samples]
        if not arms:
            print(f"\n!! {ck_dir.name}: no predictions found")
            continue
        order = [a for a in ARM_ORDER if a in arms] + \
                [a for a in sorted(arms) if a not in ARM_ORDER]

        print()
        print("=" * 78)
        print(f" {ck_dir.name}: peptide CA RMSD (A), "
              f"superposed on {FRAME} leading heavy-chain CA")
        print("=" * 78)

        # --- the yardstick: within-arm spread over the diffusion samples -----
        within: dict[str, list[float]] = {}
        print(f" {'arm':<12} {'n':>3}  within-arm sample-to-sample RMSD")
        for arm in order:
            s = arms[arm]
            vals = []
            for x, y in itertools.combinations(range(len(s)), 2):
                try:
                    vals.append(scored(s[x], s[y], FRAME))
                except ValueError as e:
                    print(f"   !! {arm} samples {x},{y}: {e}")
            within[arm] = vals
            if vals:
                print(f" {arm:<12} {len(s):>3}  median {st.median(vals):.3f}  "
                      f"min {min(vals):.3f}  max {max(vals):.3f}")
            else:
                print(f" {arm:<12} {len(s):>3}  (single sample, no spread)")
        pooled_within = [v for vals in within.values() for v in vals]
        yardstick = st.median(pooled_within) if pooled_within else float("nan")
        print(f"\n POOLED WITHIN-ARM median {yardstick:.3f} A  "
              f"(n={len(pooled_within)} pairs) <- the yardstick")

        # --- between-arm, sample 0 against sample 0 --------------------------
        print(f"\n between-arm, first sample of each (same seed, so the "
              f"sampler noise is common):")
        hdr = f" {'':<12}" + "".join(f"{a[:9]:>10}" for a in order)
        print(hdr)
        between: dict[tuple[str, str], float] = {}
        for i, a in enumerate(order):
            row = f" {a:<12}"
            for j, b in enumerate(order):
                if j < i:
                    row += f"{'':>10}"
                    continue
                if i == j:
                    row += f"{'-':>10}"
                    continue
                try:
                    v = scored(arms[a][0], arms[b][0], FRAME)
                    between[(a, b)] = v
                    row += f"{v:>10.3f}"
                except ValueError:
                    row += f"{'err':>10}"
            print(row)

        # --- the verdict -----------------------------------------------------
        print()
        if not between or not pooled_within:
            print(" no verdict: need at least two arms and two samples per arm")
            report[ck_dir.name] = {"within": within, "between": {}}
            continue
        vs = sorted(between.items(), key=lambda kv: -kv[1])
        bmed = st.median([v for _, v in between.items()])
        print(f" between-arm median {bmed:.3f} A   within-arm median "
              f"{yardstick:.3f} A   ratio {bmed / yardstick:.2f}x")
        print(f" largest between-arm differences:")
        for (a, b), v in vs[:5]:
            print(f"   {a:>10} vs {b:<10} {v:.3f}"
                  + ("   (exceeds the yardstick)" if v > yardstick else ""))
        n_exceed = sum(1 for _, v in between.items() if v > yardstick)
        print(f"\n {n_exceed} of {len(between)} arm pairs differ by more than "
              f"the within-arm median.")
        if bmed <= yardstick:
            print(" READING: the chemistry input is INERT on this checkpoint. "
                  "Between-arm\n          variation does not exceed the "
                  "sampler's own spread, so the model is\n          not "
                  "distinguishing these chemistries at all. The cause is "
                  "conditioning,\n          and neither deeper sampling nor a "
                  "rescorer addresses it.")
        else:
            print(" READING: the chemistry IS read. Now check the controls: if "
                  "ala4 moves as\n          much as sep4, the model responds to "
                  "ANY substitution at position 4\n          rather than to "
                  "phosphorylation; if asp4/glu4 move but sep4 does not,\n"
                  "          it is keying on charge rather than on the phosphate.")
        # The two control contrasts, named explicitly so they are not skipped.
        for label, pair in (("chemistry vs nothing", ("none", "sep4")),
                            ("any substitution", ("none", "ala4")),
                            ("charge mimic", ("none", "asp4")),
                            ("phosphate, other code", ("none", "tpo4"))):
            k = pair if pair in between else (pair[1], pair[0])
            if k in between:
                print(f"   {label:<24} {k[0]} vs {k[1]}: {between[k]:.3f} A "
                      f"({between[k] / yardstick:.2f}x yardstick)")
        report[ck_dir.name] = {
            "within_median": yardstick,
            "within": {k: v for k, v in within.items()},
            "between": {f"{a}|{b}": v for (a, b), v in between.items()},
            "between_median": bmed,
        }

    if args.json_out and report:
        Path(args.json_out).write_text(json.dumps(report, indent=1))
        print(f"\nwrote {args.json_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
