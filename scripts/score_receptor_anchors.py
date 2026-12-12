#!/usr/bin/env python3
"""How accurate are the RECEPTOR side chains a restraint anchors to?

WHY THIS FILE EXISTS. An earlier version of
reports/RESULT_the_anchors_are_wrong_too.md published a side-chain error table
that an independent audit could not reproduce under ANY of six definitions
(it reported Arg62 4.227 A where every definition gives 2.1-5.2, and the
glutamate rows matched RMS while the arginine row matched nothing). That is the
second time this repo has published a table assembled from more than one
computation. So: ONE definition, stated in the output, computed here, and
nowhere else.

THE DEFINITION, printed with every table:
  frame        heavy-chain CA, resnum <= 180 (the groove: alpha1 + alpha2),
               Kabsch onto the deposit over residues present in BOTH
  atoms        side-chain heavy atoms beyond CB, INCLUSIVE of CB
                 ARG: CB CG CD NE CZ NH1 NH2
                 GLU: CB CG CD OE1 OE2
  statistic    MEAN over those atoms of the per-atom distance, after
               superposition; then mean +- sd over the samples of an arm
  Both the mean-over-atoms and the RMS-over-atoms are printed, because the
  earlier table appears to have mixed them.
"""
from __future__ import annotations
import argparse, glob, statistics as st, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))   # for -I
import numpy as np
from score_restraint_v2 import read_atoms_cif, aa_residues, frame_ca, kabsch

SC = {"ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
      "GLU": ("CB", "CG", "CD", "OE1", "OE2")}
TARGETS = (62, 63, 163)


def heavy_chain(x: dict) -> str:
    return max(((len(aa_residues(v)), c) for c, v in x.items()))[1]


def score(pred: dict, xtal: dict) -> dict:
    pm, xm = heavy_chain(pred), heavy_chain(xtal)
    pf, xf = frame_ca(pred, pm), frame_ca(xtal, xm)
    shared = sorted(set(pf) & set(xf))
    if len(shared) < 150:
        raise SystemExit(f"frame too small: {len(shared)}")
    mob = np.array([pf[i] for i in shared])
    tgt = np.array([xf[i] for i in shared])
    tf = kabsch(mob, tgt)      # returns the transform, not (R, t, rmsd)
    fit = float(np.sqrt((np.linalg.norm(tf(mob) - tgt, axis=1) ** 2).mean()))
    out = {"n_frame": len(shared), "fit": fit}
    for rn in TARGETS:
        pr, xr = pred[pm].get(rn, {}), xtal[xm].get(rn, {})
        nm = xr.get("name")
        if nm not in SC:
            raise SystemExit(f"residue {rn} is {nm}, not ARG/GLU")
        if pr.get("name") != nm:
            raise SystemExit(f"residue {rn}: predicted {pr.get('name')} "
                             f"but deposit {nm} -- not comparable")
        ds = []
        for an in SC[nm]:
            if an not in pr or an not in xr:
                raise SystemExit(f"residue {rn} missing atom {an}")
            ds.append(float(np.linalg.norm(tf(pr[an]) - xr[an])))
        out[f"{nm}{rn}_mean"] = float(np.mean(ds))
        out[f"{nm}{rn}_rms"] = float(np.sqrt(np.mean(np.square(ds))))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--crystal", type=Path, required=True)
    ap.add_argument("--arms", nargs="+", required=True)
    a = ap.parse_args()
    xtal = read_atoms_cif(a.crystal)
    print(__doc__.split("THE DEFINITION")[1].split('"""')[0].rstrip())
    print()
    keys = [k for k in score(read_atoms_cif(sorted(glob.glob(
        str(a.root / a.arms[0] / "**" / "*.cif"), recursive=True))[0]), xtal)
        if k.endswith(("_mean", "_rms"))]
    print("  %-18s %4s %7s  %s" % ("arm", "n", "fit", "".join(
        k.replace("_mean", " mean").replace("_rms", " RMS").rjust(16)
        for k in keys)))
    for arm in a.arms:
        fs = sorted(glob.glob(str(a.root / arm / "**" / "*.cif"),
                              recursive=True))
        if not fs:
            print(f"  -- {arm}: nothing on disk")
            continue
        rows = [score(read_atoms_cif(f), xtal) for f in fs]
        print("  %-18s %4d %7.3f  %s" % (
            arm, len(rows), st.mean(r["fit"] for r in rows),
            "".join(("%.3f+-%.3f" % (st.mean(r[k] for r in rows),
                                     st.pstdev([r[k] for r in rows]))).rjust(16)
                    for k in keys)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
