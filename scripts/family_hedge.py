#!/usr/bin/env python3
"""Two questions: is the prediction the AVERAGE of the family's crystals, and are
the different states' predictions within model noise of each other?

Saif's questions, and they separate mechanisms the pose-frequency analysis cannot.
"Collapses onto one real conformer" and "hedges toward the mean of the conformers
it saw" both produce a single state-independent output, but they are different
failures with different fixes, and the nearest-crystal statistic cannot tell them
apart: a hedged structure sitting between two crystals is still NEAREST to one of
them, and gets reported as collapse onto it.

QUESTION 1 -- is the output the average of the crystals?
For each record the ensemble-mean peptide is compared against three targets in
one common frame:
    own      that record's own crystal
    modal    the crystal its samples most often land nearest
    xtalavg  the COORDINATE AVERAGE of every crystal in the family
If xtalavg is the closest of the three, the model is hedging toward the mean of
the conformers rather than committing to any one of them. A coordinate average of
structures is not a physical structure; it is used only as a comparison target,
and `avg-strain` reports how far it is from the nearest real crystal so its
artificiality is visible rather than hidden.

QUESTION 2 -- are the states' predictions within model noise of each other?
    within   mean pairwise RMSD among one record's own samples: MODEL NOISE
    between  mean pairwise RMSD between samples of two different records
    sep      distance between the two records' ensemble MEANS
    sem      that mean's own sampling error, within / sqrt(n), so a small sep can
             be told from a sep that is merely unresolved at n=10
If between is within noise of within, and sep is at or below sem, the two states'
predictions are statistically indistinguishable and the model's output does not
depend on the chemical state at all.

LIMITS
 * 10 samples per record, so sem is crude and these are descriptive statistics,
   not a hypothesis test.
 * All records are train-or-validation era.
 * Families with crystals below the 0.287-0.870 A crystal-form floor cannot
   answer question 1, since there every target coincides; they are marked.
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict
from itertools import combinations

import numpy as np

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEP": "S", "TPO": "T", "PTR": "Y",
}


def _load():
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            "score_phosbench.py")).read()
    ns = {"__name__": "_helpers"}
    exec(src.replace('if __name__ == "__main__":', "if False:"), ns)
    return ns


H = _load()
kabsch, rmsd, load_arm = H["kabsch"], H["rmsd"], H["load_arm"]


def seq_of(rec, peptide):
    got = rec._chain(peptide)
    if got is None:
        return None
    rn, ri = got
    return "".join(AA3.get(rec.rn[ri + k], "X") for k in range(rn))


def main():
    if len(sys.argv) < 2:
        print("usage: family_hedge.py <arm_dir>")
        return 2
    print(__doc__)
    recs, missing, bad = load_arm(sys.argv[1])
    for b in bad:
        print(f"  REJECTED {b}")
    fam = defaultdict(list)
    for pid, r in sorted(recs.items()):
        ps, ms = seq_of(r, True), seq_of(r, False)
        if ps and ms:
            fam[(ps, ms[:180])].append(pid)
    multi = {k: v for k, v in fam.items() if len(v) > 1}

    q1_hedge = q1_total = 0
    q2_indist = q2_total = 0
    for (ps, _), members in sorted(multi.items(), key=lambda x: -len(x[1])):
        gm = {m: recs[m].groove_map() for m in members}
        shared = set(gm[members[0]])
        for m in members[1:]:
            shared &= set(gm[m])
        shared = sorted(shared)
        pidx = {m: recs[m].peptide_idx() for m in members}
        if len(shared) < 120 or len({len(v) for v in pidx.values()}) != 1:
            continue

        print("=" * 76)
        print(f"  FAMILY  {ps}   {' '.join(members)}")
        ref = recs[members[0]].true[[gm[members[0]][q] for q in shared]]
        xtal, ens = {}, {}
        for m in members:
            T = kabsch(recs[m].true[[gm[m][q] for q in shared]], ref)
            xtal[m] = T(recs[m].true[pidx[m]])
            S = []
            for k in range(recs[m].n):
                Tk = kabsch(recs[m].pred[k][[gm[m][q] for q in shared]], ref)
                S.append(Tk(recs[m].pred[k][pidx[m]]))
            ens[m] = np.stack(S)

        xavg = np.mean([xtal[m] for m in members], axis=0)
        strain = min(rmsd(xavg, xtal[m]) for m in members)
        maxsep = max(rmsd(xtal[a], xtal[b]) for a, b in combinations(members, 2))
        floor = maxsep < 0.29
        print(f"    crystals span {maxsep:.3f} A; their coordinate average sits "
              f"{strain:.3f} A from the nearest real crystal"
              + ("   [BELOW THE CRYSTAL FLOOR -- Q1 unanswerable here]"
                 if floor else ""))

        print("\n    Q1  ensemble mean vs three targets (A)")
        print("      %-8s %8s %8s %8s   %s"
              % ("record", "own", "modal", "xtalavg", "closest"))
        for m in members:
            mu = ens[m].mean(0)
            cnt = defaultdict(int)
            for k in range(recs[m].n):
                ds = {t: rmsd(ens[m][k], xtal[t]) for t in members}
                cnt[min(ds, key=ds.get)] += 1
            modal = max(cnt, key=cnt.get)
            d = {"own": rmsd(mu, xtal[m]), "modal": rmsd(mu, xtal[modal]),
                 "xtalavg": rmsd(mu, xavg)}
            win = min(d, key=d.get)
            if not floor:
                q1_total += 1
                q1_hedge += (win == "xtalavg")
            print("      %-8s %8.3f %8.3f %8.3f   %s"
                  % (m, d["own"], d["modal"], d["xtalavg"],
                     win + (f" (modal={modal})" if win == "modal" else "")))

        print("\n    Q2  are the states' predictions within model noise?")
        print("      %-17s %8s %8s %8s %8s   %s"
              % ("pair", "within", "between", "sep", "sem", "verdict"))
        for a, b in combinations(members, 2):
            wa = np.mean([rmsd(ens[a][i], ens[a][j])
                          for i, j in combinations(range(recs[a].n), 2)])
            wb = np.mean([rmsd(ens[b][i], ens[b][j])
                          for i, j in combinations(range(recs[b].n), 2)])
            within = 0.5 * (wa + wb)
            between = np.mean([rmsd(ens[a][i], ens[b][j])
                               for i in range(recs[a].n)
                               for j in range(recs[b].n)])
            sep = rmsd(ens[a].mean(0), ens[b].mean(0))
            sem = within / np.sqrt(min(recs[a].n, recs[b].n))
            ind = between <= 1.1 * within and sep <= 2.0 * sem
            q2_total += 1
            q2_indist += ind
            print("      %-17s %8.3f %8.3f %8.3f %8.3f   %s"
                  % (f"{a}/{b}", within, between, sep, sem,
                     "INDISTINGUISHABLE" if ind
                     else "distinguishable" if sep > 2.0 * sem
                     else "borderline"))
        print()

    print("=" * 76)
    print(f"  Q1: the coordinate average of the family's crystals is the closest "
          f"target for {q1_hedge} of {q1_total} records above the floor.")
    print(f"  Q2: {q2_indist} of {q2_total} same-family state pairs have "
          f"predictions that are statistically indistinguishable.")
    print()
    print("  within  = mean pairwise RMSD among one record's samples (MODEL NOISE)")
    print("  between = mean pairwise RMSD across two records' samples")
    print("  sep     = distance between the two ensembles' MEANS")
    print("  sem     = within / sqrt(n), the sampling error of that mean")
    return 0


if __name__ == "__main__":
    sys.exit(main())
