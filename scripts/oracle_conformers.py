#!/usr/bin/env python3
"""Is the correct conformer AVAILABLE in the ensemble? Oracle RMSD to each crystal.

WHY THIS EXISTS. The direction test in score_phosbench.py asks whether the
DIFFERENCE between a phospho sample and an unphospho sample points along the
crystal's displacement. Saif's objection, which is correct: that statistic can
report "absent" even when both exact target conformers are present in the two
ensembles, because a difference of two arbitrarily chosen samples need not align
with the crystal difference, and because the matched within-state maximum used as
its control rises with ensemble diversity. Conclusions about SELECTION cannot be
drawn from it.

The direct question is instead:

    For each record, does ANY sample come close to that record's own crystal?

If the phospho record's ensemble contains the phospho crystal and the unphospho
record's ensemble contains the unphospho crystal, then a perfect selector would
recover the state change, and selection is viable regardless of what the
difference statistic says.

THE DISCRIMINATION TEST, which is the part that actually decides selection.
Being close to your own crystal is not enough if you are equally close to the
other state's crystal -- a selector would have nothing to key on. So for every
sample we measure the RMSD to BOTH crystals of the pair and report:

  own     oracle (minimum over samples) RMSD to the record's OWN crystal
  other   oracle RMSD to the PARTNER's crystal
  margin  (best-other) - (best-own): positive means the ensemble is genuinely
          closer to the right answer than to the wrong one
  n_right how many of the samples are closer to their own crystal than to the
          partner's -- if this is near half, the two states are indistinguishable
          in the ensemble and no selector can separate them

Both crystals are placed in one common frame first, so "distance to the other
crystal" is meaningful.

HONEST LIMITS
 * Oracle minima are optimistic by construction: they are a floor on what a
   perfect selector could reach, not what any computable score would reach.
 * Every record is train-or-validation era, so no absolute accuracy claim.
 * For pairs whose crystals differ by less than the 0.287-0.870 A crystal-form
   floor, "own vs other" is not a meaningful distinction and the margin is noise.
"""
from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def _load_helpers():
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "score_phosbench.py")).read()
    ns = {"__name__": "_helpers"}
    exec(src.replace('if __name__ == "__main__":', "if False:"), ns)
    return ns


H = _load_helpers()
Rec, kabsch, rmsd, PAIRS = H["Rec"], H["kabsch"], H["rmsd"], H["PAIRS"]
load_arm = H["load_arm"]


def main():
    if len(sys.argv) < 2:
        print("usage: oracle_conformers.py <arm_dir>")
        return 2
    arm_dir = sys.argv[1]
    print(__doc__)
    recs, missing, bad = load_arm(arm_dir)
    if missing:
        print(f"  NO DUMP: {' '.join(sorted(missing))}")
    for b in bad:
        print(f"  REJECTED {b}")
    if not recs:
        print("  !! nothing loadable"); return 1
    print(f"  loaded {len(recs)} records, "
          f"samples {sorted({r.n for r in recs.values()})}\n")

    print("  %-12s %-6s %7s %7s %8s %8s %8s  %s"
          % ("pair", "record", "own", "other", "margin", "mean-own",
             "n_right", "verdict"))
    rows = []
    for unp, pho in PAIRS:
        if unp not in recs or pho not in recs:
            continue
        a, b = recs[unp], recs[pho]
        pa, pb = a.peptide_idx(), b.peptide_idx()
        if len(pa) != len(pb) or len(pa) < 8:
            continue
        ga, gb = a.groove_map(), b.groove_map()
        shared = sorted(set(ga) & set(gb))
        if len(shared) < 120:
            continue
        ref = b.true[[gb[k] for k in shared]]
        # both crystals into the common frame (b's truth frame)
        Ta = kabsch(a.true[[ga[k] for k in shared]], ref)
        xtal_a = Ta(a.true[pa])
        xtal_b = b.true[pb]
        sep = rmsd(xtal_a, xtal_b)

        out = []
        for tag, rec, gmap, idx, own, other in (
                (unp, a, ga, pa, xtal_a, xtal_b),
                (pho, b, gb, idx_b := pb, xtal_b, xtal_a)):
            d_own, d_oth = [], []
            for k in range(rec.n):
                src = rec.pred[k][[gmap[q] for q in shared]]
                T = kabsch(src, ref)
                p = T(rec.pred[k][idx])
                d_own.append(rmsd(p, own))
                d_oth.append(rmsd(p, other))
            d_own, d_oth = np.array(d_own), np.array(d_oth)
            best_own, best_oth = float(d_own.min()), float(d_oth.min())
            n_right = int((d_own < d_oth).sum())
            out.append((tag, best_own, best_oth, best_oth - best_own,
                        float(d_own.mean()), n_right, rec.n))
        for tag, bo, bt, mg, mo, nr, nn in out:
            v = ("recovers its own state" if mg > 0.3 else
                 "cannot distinguish" if abs(mg) <= 0.3 else
                 "CLOSER TO THE WRONG STATE")
            print("  %-12s %-6s %7.3f %7.3f %+8.3f %8.3f %5d/%-3d %s"
                  % (f"{unp}/{pho}", tag, bo, bt, mg, mo, nr, nn, v))
        print("  %-12s %-6s  crystals differ by %.3f A"
              % ("", "", sep))
        rows.append((f"{unp}/{pho}", sep, out))
        print()

    if not rows:
        print("  nothing scored"); return 1

    real = [r for r in rows if r[1] > 1.0]
    print(f"  SUMMARY over the {len(real)} pairs whose crystals differ by >1 A")
    print("  (below that the two states are within crystal-form reproducibility")
    print("   and 'own vs other' is not a meaningful distinction)\n")
    ok = 0
    for key, sep, out in real:
        margins = [o[3] for o in out]
        good = all(m > 0.3 for m in margins)
        ok += good
        print("    %-12s crystal sep %5.2f A   margins %+6.3f / %+6.3f   %s"
              % (key, sep, margins[0], margins[1],
                 "BOTH states recoverable" if good else "not both"))
    print()
    print(f"  {ok} of {len(real)} pairs have BOTH conformers available to a "
          f"perfect selector.")
    print()
    print("  Reading: if this count is high, SELECTION IS VIABLE and the earlier")
    print("  direction result must not be read as ruling it out. If it is low,")
    print("  the target conformers genuinely are not in the ensemble and the")
    print("  problem is generation or conditioning.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
