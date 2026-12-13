#!/usr/bin/env python3
"""RESTRAINT CANDIDATES AT P5-P8 -- ALL ATOMS, NOT JUST THE PHOSPHATE.

Correcting an overreach. I measured the P6 PHOSPHATE GROUP against MHC polar
atoms at 5 A, found none, and concluded no restraint was possible at P6. But a
contact restraint can name ANY atom pair. P6's backbone and CB, and every atom
of P7, were never examined. P6 moves 5.61 A between states and P7 moves 3.80 A,
so this is where a restraint should go if one exists.

Reports, for each peptide position P5-P8 and each of its atoms, the MHC partners
within 8 A in 7DYN, and whether that pair recurs across the family deposits with
a usable spread. A candidate is only worth running if the family gives it a
window.

SELF-CHECK WITH TEETH: the known P4 phosphate -- ARG62 NH1 pair must come out of
the generic scan at 2.698 A (the value this project already established by a
different code path), and a deliberately impossible position index must yield
nothing rather than silently falling back to a valid one.
"""
import sys, glob
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import read_atoms_cif, aa_residues

CUT = 8.0
FAM = sorted(glob.glob('/Users/saifsyed08/work/structures/*.cif'))


def chains(x):
    cnt = {k: len(aa_residues(v)) for k, v in x.items()}
    m = max(cnt, key=cnt.get)
    return m, [k for k, n in cnt.items() if k != m and 8 <= n <= 12][-1]


def pep_res(x, pos):
    """1-based peptide position -> (resnum, atomdict) or None."""
    m, p = chains(x)
    nums = sorted(aa_residues(x[p]))
    if not 1 <= pos <= len(nums):
        return None
    n = nums[pos - 1]
    return n, x[p][n], m


def pairs_for(x, pos, cut=CUT):
    got = pep_res(x, pos)
    if got is None:
        return {}
    rn, res, m = got
    out = {}
    for an, v in res.items():
        if an == 'name' or not isinstance(v, np.ndarray):
            continue
        for mrn, mat in x[m].items():
            if mat.get('name') == 'HOH':
                continue
            for man, mv in mat.items():
                if man == 'name' or not isinstance(mv, np.ndarray):
                    continue
                d = float(np.linalg.norm(v - mv))
                if d < cut:
                    out[(an, mrn, mat.get('name'), man)] = d
    return out


def main():
    print(__doc__)
    x = read_atoms_cif('/Users/saifsyed08/work/structures/7dyn.cif')
    print('  SELF-CHECK')
    p4 = pairs_for(x, 4)
    k = [kk for kk in p4 if kk[0] in ('O1P', 'OP1', 'O2P', 'OP2', 'O3P', 'OP3', 'P')
         and kk[1] == 62 and kk[3] == 'NH1']
    best = min(p4[kk] for kk in k)
    print('    P4 phosphate--ARG62 NH1 from the generic scan: %.3f A '
          '(established: 2.698)' % best)
    assert abs(best - 2.698) < 0.01, best
    assert pairs_for(x, 99) == {}, 'impossible position did not return empty'
    print('    position 99 returns nothing, no silent fallback.')
    print('    passes.')
    seqname = {}
    for pos in (5, 6, 7, 8):
        got = pep_res(x, pos)
        seqname[pos] = got[1].get('name')
    print('\n  7DYN peptide: ' + ', '.join('P%d=%s' % (p, seqname[p]) for p in (5, 6, 7, 8)))
    for pos in (6, 7):
        pr = pairs_for(x, pos)
        print('\n  ====== P%d (%s): %d MHC atom pairs < %.0f A ======'
              % (pos, seqname[pos], len(pr), CUT))
        if not pr:
            print('    none'); continue
        # family spread for each pair
        rows = []
        for (an, mrn, mnm, man), d in pr.items():
            vals = []
            for f in FAM:
                try:
                    y = read_atoms_cif(f)
                    g = pep_res(y, pos)
                    if g is None: continue
                    rn2, res2, m2 = g
                    if an not in res2 or mrn not in y[m2] or man not in y[m2][mrn]:
                        continue
                    vals.append(float(np.linalg.norm(res2[an] - y[m2][mrn][man])))
                except Exception:
                    continue
            if len(vals) >= 5:
                rows.append((max(vals) - min(vals), len(vals), an, mrn, mnm, man,
                             d, min(vals), max(vals)))
        rows.sort()
        print('    %-6s %-4s %-5s %-5s %8s %7s %7s %5s' %
              ('pepAt', 'res', 'name', 'mhcAt', '7DYN', 'famMin', 'famMax', 'n'))
        for sp, n, an, mrn, mnm, man, d, lo, hi in rows[:12]:
            print('    %-6s %-4d %-5s %-5s %8.3f %7.3f %7.3f %5d'
                  % (an, mrn, mnm, man, d, lo, hi, n))
        print('    (%d pairs seen in >=5 deposits; showing the 12 tightest '
              'family spreads)' % len(rows))


if __name__ == '__main__':
    main()
