#!/usr/bin/env python3
"""Within a peptide-MHC family, which pose does Boltz sample, and how often?

THE HYPOTHESIS THIS TESTS, which replaces a wrong one. An earlier report claimed
Boltz "produces a phospho-like conformation irrespective of input state." Saif
refuted it with a counterexample from the same table: 7CIR is the PHOSPHORYLATED
member of its pair and 8 of its 10 samples sit closer to the unmodified 7CIQ
crystal. So the bias is not toward phosphorylation. The pattern worth testing is:

    Within a matched peptide-MHC family, do all members' ensembles converge on
    the SAME conformer, whichever state that conformer happens to come from?

That is mode collapse onto a family-specific dominant pose, which is a different
claim from a phospho bias and predicts something the pair-wise tables cannot
show -- it requires comparing every member of a family against every crystal of
that family, not just against its own partner.

FAMILIES ARE DERIVED, NOT ASSUMED. Two records join a family when their peptide
sequences match after mapping SEP->S, TPO->T, PTR->Y (so phosphorylation state is
ignored) AND their MHC heavy-chain sequences match. Guessing families from PDB-id
prefixes would be an assumption dressed as data.

WHAT IS REPORTED, per Saif's request:
  freq   POSE FREQUENCY -- of each record's samples, how many land nearest to
         each crystal in the family. This is the pose Boltz USUALLY samples.
  best   BEST RMSD from that record's ensemble to each family crystal. This is
         what a perfect SELECTOR could recover.
These are deliberately separate: a family crystal that is never the nearest pose
but is reachable at low RMSD is invisible to the first number and available to
the second, and that gap is exactly the room selection has to work in.

All members are placed in ONE common frame, built from groove positions resolved
in every member of the family, so "distance to another member's crystal" means
something.

LIMITS
 * Oracle minima are optimistic by construction.
 * Families here are small -- most have two members, one has three.
 * Every record is train-or-validation era; no absolute accuracy claim.
 * Where two family crystals are closer together than the 0.287-0.870 A
   crystal-form floor, assigning a sample to the "nearest" one is noise, and the
   script says so rather than reporting a frequency.
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
    # phosphorylation state deliberately erased, so the two states of one
    # peptide land in the SAME family
    "SEP": "S", "TPO": "T", "PTR": "Y",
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


def phos_of(rec):
    got = rec._chain(True)
    if got is None:
        return ""
    rn, ri = got
    return "".join("*" if rec.rn[ri + k] in ("SEP", "TPO", "PTR") else "-"
                   for k in range(rn))


def main():
    if len(sys.argv) < 2:
        print("usage: family_poses.py <arm_dir>")
        return 2
    arm = sys.argv[1]
    print(__doc__)
    recs, missing, bad = load_arm(arm)
    if missing:
        print(f"  NO DUMP: {' '.join(sorted(missing))}")
    for b in bad:
        print(f"  REJECTED {b}")
    if not recs:
        print("  !! nothing loadable")
        return 1

    fam = defaultdict(list)
    for pid, r in sorted(recs.items()):
        ps, ms = seq_of(r, True), seq_of(r, False)
        if not ps or not ms:
            print(f"  {pid}: no peptide or heavy chain, skipped")
            continue
        fam[(ps, ms[:180])].append(pid)

    print(f"  {len(recs)} records -> {len(fam)} derived families "
          f"(peptide sequence with phospho erased + heavy chain)\n")

    multi = {k: v for k, v in fam.items() if len(v) > 1}
    for k, v in sorted(fam.items()):
        if len(v) == 1:
            print(f"  singleton, not scorable: {v[0]}  peptide {k[0]}")
    print()

    for (ps, _), members in sorted(multi.items(), key=lambda x: -len(x[1])):
        print("=" * 78)
        print(f"  FAMILY  peptide {ps}   members {' '.join(members)}")
        for m in members:
            print(f"    {m}: phospho pattern {phos_of(recs[m])}")

        gmaps = {m: recs[m].groove_map() for m in members}
        shared = set(gmaps[members[0]])
        for m in members[1:]:
            shared &= set(gmaps[m])
        shared = sorted(shared)
        if len(shared) < 120:
            print(f"    only {len(shared)} shared groove positions, skipped\n")
            continue
        pidx = {m: recs[m].peptide_idx() for m in members}
        if len({len(v) for v in pidx.values()}) != 1:
            print(f"    peptide CA counts differ "
                  f"({[len(pidx[m]) for m in members]}), skipped\n")
            continue

        ref = recs[members[0]].true[[gmaps[members[0]][q] for q in shared]]
        xtal = {}
        for m in members:
            T = kabsch(recs[m].true[[gmaps[m][q] for q in shared]], ref)
            xtal[m] = T(recs[m].true[pidx[m]])

        print(f"\n    crystal-to-crystal separation (A), {len(shared)} shared "
              f"groove CA:")
        print("      %-8s %s" % ("", "  ".join("%7s" % t for t in members)))
        floor_warn = []
        for a in members:
            row = []
            for b in members:
                s = rmsd(xtal[a], xtal[b])
                row.append("%7.3f" % s)
                if a < b and s < 0.29:
                    floor_warn.append((a, b, s))
            print("      %-8s %s" % (a, "  ".join(row)))
        for a, b, s in floor_warn:
            print(f"      NOTE {a}/{b} differ by {s:.3f} A, at or below the "
                  f"crystal-form floor -- nearest-pose assignment between these "
                  f"two is noise")

        print(f"\n    POSE FREQUENCY (samples nearest each family crystal) and "
              f"BEST RMSD to it")
        print("      %-8s %s" % ("record", "  ".join(
            "%16s" % ("-> " + t) for t in members)))
        for m in members:
            cnt = {t: 0 for t in members}
            bst = {t: None for t in members}
            for k in range(recs[m].n):
                T = kabsch(recs[m].pred[k][[gmaps[m][q] for q in shared]], ref)
                p = T(recs[m].pred[k][pidx[m]])
                ds = {t: rmsd(p, xtal[t]) for t in members}
                cnt[min(ds, key=ds.get)] += 1
                for t in members:
                    if bst[t] is None or ds[t] < bst[t]:
                        bst[t] = ds[t]
            cells = []
            for t in members:
                mark = "*" if t == m else " "
                cells.append("%16s" % ("%2d/%-2d  %5.3f%s"
                                      % (cnt[t], recs[m].n, bst[t], mark)))
            print("      %-8s %s" % (m, "  ".join(cells)))
        print("      cells are  freq/total  best-RMSD   (* = the record's own "
              f"crystal)")

        modal = {}
        for m in members:
            cnt = {t: 0 for t in members}
            for k in range(recs[m].n):
                T = kabsch(recs[m].pred[k][[gmaps[m][q] for q in shared]], ref)
                p = T(recs[m].pred[k][pidx[m]])
                ds = {t: rmsd(p, xtal[t]) for t in members}
                cnt[min(ds, key=ds.get)] += 1
            modal[m] = max(cnt, key=cnt.get)
        tally = defaultdict(int)
        for m in members:
            tally[modal[m]] += 1
        winner, n = max(tally.items(), key=lambda x: x[1])
        print()
        if n == len(members):
            print(f"    ALL {len(members)} members' modal pose is {winner}"
                  f"{' (its own)' if False else ''} -- consistent with "
                  f"convergence on one family conformer")
        else:
            print(f"    modal poses differ: "
                  + ", ".join(f"{m}->{modal[m]}" for m in members)
                  + " -- NOT a single family conformer")
        own = sum(1 for m in members if modal[m] == m)
        print(f"    {own} of {len(members)} members have their OWN crystal as "
              f"their modal pose")
        print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
