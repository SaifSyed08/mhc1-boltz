#!/usr/bin/env python3
"""WHAT DOES THE P6 PHOSPHATE TOUCH, AND IS IT CONSERVED?

Every restraint arm so far targeted the P4 phosphate against Arg62. The
response profile says P4's backbone is state-independent (0.298 A) and the real
movement is P6 (5.61 A) and P7 (3.80 A). So: what is in contact range of the P6
phosphate, which of those contacts recur across the family, and is there a
symmetric-target pair at P6 of the kind that worked at P4?

SELF-CHECK WITH TEETH: the P4 phosphate must reproduce the ARG62 contact this
project already established, and the two phospho residues must be DIFFERENT
residues with different environments -- if the P6 lookup silently returned P4
again, the two contact lists would be identical and that must be caught.
"""
import sys, glob
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import read_atoms_cif, aa_residues

PH = ('P', 'O1P', 'O2P', 'O3P', 'OP1', 'OP2', 'OP3')
CUT = 5.0


def chains(x):
    cnt = {k: len(aa_residues(v)) for k, v in x.items()}
    m = max(cnt, key=cnt.get)
    return m, [k for k, n in cnt.items() if k != m and 8 <= n <= 12][-1]


def phosphos(x, pep):
    """ALL phospho residues, in sequence order, with their 1-based position."""
    nums = sorted(aa_residues(x[pep]))
    return [(i + 1, n, x[pep][n]) for i, n in enumerate(nums)
            if x[pep][n].get('name') in ('SEP', 'TPO', 'PTR')]


def contacts(res, x, mhc):
    ox = [v for a, v in res.items() if a in PH and isinstance(v, np.ndarray)]
    assert ox, 'no phosphate atoms'
    out = {}
    for rn, at in x[mhc].items():
        nm = at.get('name', '')
        if nm == 'HOH':
            continue
        for an, v in at.items():
            if an == 'name' or not isinstance(v, np.ndarray):
                continue
            if an[:1] not in ('N', 'O'):
                continue
            d = min(float(np.linalg.norm(v - o)) for o in ox)
            if d < CUT:
                k = (rn, nm)
                if k not in out or d < out[k][0]:
                    out[k] = (d, an)
    return out


def main():
    print(__doc__)
    x = read_atoms_cif('/Users/saifsyed08/work/structures/7dyn.cif')
    m, p = chains(x)
    ps = phosphos(x, p)
    print('  7DYN phospho residues: ' + ', '.join(
        'P%d (%s, resnum %d)' % (i, r.get('name'), n) for i, n, r in ps))
    assert len(ps) >= 2, ps
    cs = {i: contacts(r, x, m) for i, n, r in ps}
    pos = sorted(cs)
    print()
    print('  SELF-CHECK')
    a62 = [k for k in cs[pos[0]] if k[0] == 62]
    print('    P%d touches ARG62: %s (the established contact)' % (pos[0], bool(a62)))
    assert a62, 'P4-Arg62 contact not reproduced'
    same = set(cs[pos[0]]) == set(cs[pos[1]])
    print('    P%d and P%d contact sets identical? %s (must be False)'
          % (pos[0], pos[1], same))
    assert not same, 'the two lookups returned the same residue'
    print('    passes: known contact reproduced, and the two sites differ.')
    for i in pos:
        print()
        print('  === P%d phosphate, MHC polar contacts < %.1f A ===' % (i, CUT))
        for (rn, nm), (d, an) in sorted(cs[i].items(), key=lambda t: t[1][0]):
            print('    %-4s %-4d %-5s %.3f A' % (nm, rn, an, d))
    # conservation across whatever family deposits are on this machine
    print()
    print('  === do the P%d partners recur in other family deposits? ===' % pos[1])
    fam = sorted(glob.glob('/Users/saifsyed08/work/structures/*.cif'))
    want = {rn for rn, nm in cs[pos[1]]}
    for f in fam:
        try:
            y = read_atoms_cif(f)
            ym, yp = chains(y)
            yps = phosphos(y, yp)
            if len(yps) < 2:
                tag = '%d phospho residue(s)' % len(yps)
                print('    %-10s %s' % (f.split('/')[-1], tag))
                continue
            yc = contacts(yps[-1][2], y, ym)
            hit = sorted(want & {rn for rn, nm in yc})
            print('    %-10s P%d partners present: %s'
                  % (f.split('/')[-1], yps[-1][0], hit if hit else 'none'))
        except Exception as e:
            print('    %-10s skipped: %s' % (f.split('/')[-1], type(e).__name__))


if __name__ == '__main__':
    main()
