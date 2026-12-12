#!/usr/bin/env python3
"""Does parent typing move the modified residue's POSITION, or only its bonds?

WHY THIS EXISTS. The four typing arms (off / prune / treatment / sham) already
ran -- jobs 3666139/40/41 and 3666774, 20 samples per arm per sequence -- and
`RESULT_typing_four_arms.md` reports broken C-N, internal OXT, CA-C stretch and
clashes. Every one of those is GEOMETRY. Nobody asked whether typing changes
WHERE the residue ends up. The structures are on disk, so the answer costs no
GPU at all.

CONVENTION, STATED BECAUSE GETTING THIS WRONG HAS ALREADY COST THIS PROJECT.
This reuses `burial_one` from pred_sasa_engines.py unchanged, which scores the
shared SER/SEP set {N,CA,C,O,CB,OG} and puts the target's OWN phosphate in
NEITHER the probe set nor the occluders. That is the `pser_sasa.py` convention,
the one that yields 7DYN P6 = **0.043**.

It is NOT the `pred_sasa.py` convention, which keeps the phosphate as an
occluder over OG and yields 7DYN P6 = **0.109**. `RESULT_sasa.md` adjudicated
that dispute in favour of quoting the dump (0.109) figures.

So: numbers from this script are comparable to each other and to pser_sasa
truth, and are NOT comparable to anything in RESULT_epr_ladder_p4.md. Do not
put them in one table. Arm-vs-arm is the inference here, and that comparison is
convention-independent because every arm is scored identically.
"""

from __future__ import annotations

import argparse
import pathlib
import statistics as st
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from pred_sasa_engines import burial_one  # noqa: E402  same convention, on purpose

REPO = pathlib.Path(__file__).resolve().parent.parent
ARMS = ("off", "prune", "treatment", "sham")
TMPL = "runs/chem_typing_{arm}/{ckpt}/{seq}/boltz_results_{seq}/predictions/{seq}"


def score_arm(arm, ckpt, seq, position, probe):
    d = REPO / TMPL.format(arm=arm, ckpt=ckpt, seq=seq)
    if not d.is_dir():
        return None, [f"no directory {d}"]
    files = sorted(list(d.glob("*.pdb")) + list(d.glob("*.cif")))
    vals, errs, resname = [], [], None
    for f in files:
        try:
            r = burial_one(f, position, probe)
            vals.append(r["burial"]); resname = r["resname"]
        except Exception as exc:
            errs.append(f"{f.name}: {exc}")
    return (vals, resname), errs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="pre")
    ap.add_argument("--seq", default="sep4_sep6")
    ap.add_argument("--positions", default="4,6")
    ap.add_argument("--probe", type=float, default=1.4)
    ap.add_argument("--truth", default="",
                    help="comma list position=value on THIS convention "
                         "(pser_sasa), e.g. 6=0.043")
    a = ap.parse_args()

    truth = {}
    for kv in filter(None, a.truth.split(",")):
        k, v = kv.split("="); truth[int(k)] = float(v)

    print(__doc__.strip().split("CONVENTION")[0].strip())
    print(f"\nCONVENTION: pser_sasa (phosphate in NEITHER probe nor occluders).")
    print(f"NOT comparable to RESULT_epr_ladder_p4.md, which uses the 0.109 "
          f"convention.\narm {a.ckpt}/{a.seq}, probe {a.probe} A\n")

    for position in [int(p) for p in a.positions.split(",")]:
        t = truth.get(position)
        print(f"== position {position}" + (f"  (crystal {t:.3f})" if t else ""))
        print(f"   {'arm':10s} {'n':>3s} {'res':>4s} {'mean':>7s} {'sd':>6s} "
              f"{'min':>6s} {'max':>6s}" + ("  err_vs_crystal" if t else ""))
        rows = {}
        for arm in ARMS:
            (res, errs) = score_arm(arm, a.ckpt, a.seq, position, a.probe)
            if res is None:
                print(f"   {arm:10s} MISSING: {errs[0]}"); continue
            vals, resname = res
            if not vals:
                print(f"   {arm:10s} no scorable file"
                      + (f" ({errs[0]})" if errs else "")); continue
            m = st.mean(vals); rows[arm] = m
            sd = st.stdev(vals) if len(vals) > 1 else float("nan")
            line = (f"   {arm:10s} {len(vals):3d} {str(resname):>4s} {m:7.3f} "
                    f"{sd:6.3f} {min(vals):6.3f} {max(vals):6.3f}")
            if t is not None:
                line += f"   {m - t:+.3f}"
            print(line)
            if errs:
                print(f"      ({len(errs)} file(s) refused: {errs[0]})")
        if "off" in rows and "treatment" in rows:
            print(f"   -> treatment - off      {rows['treatment']-rows['off']:+.3f}")
        if "prune" in rows and "treatment" in rows:
            print(f"   -> treatment - prune    {rows['treatment']-rows['prune']:+.3f}"
                  f"   (typing alone, atom set held fixed)")
        if "treatment" in rows and "sham" in rows:
            print(f"   -> treatment - sham     {rows['treatment']-rows['sham']:+.3f}"
                  f"   (correct vs wrong parent)")
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
