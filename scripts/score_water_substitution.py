#!/usr/bin/env python3
"""DOES THE MODEL SUBSTITUTE PROTEIN CONTACTS FOR THE MISSING WATER CAGE?

The deposits say 61% of the P4 phosphate's polar contacts are water (17 of 28
over six entries). Co-folding models predict without explicit solvent, so the
phosphate's dominant coordination cannot be represented at all. That is the
claim I intend to present, so it should make a falsifiable prediction first.

PRE-REGISTERED PREDICTION, written before the numbers:
  If the model compensates for the absent water cage by packing the phosphate
  against PROTEIN instead, then in predictions the phosphate oxygens should sit
  CLOSER to protein polar atoms than they do in the crystal, and should have
  MORE protein contacts.
    supports  : predicted min-distance SHORTER than crystal, more contacts
    refutes   : predicted min-distance same or LONGER, or fewer contacts
    ambiguous : difference inside the sample spread

The crystal is measured with waters EXCLUDED, so both sides count the same
thing: phosphate-to-protein only. Water is the thing that is missing, not the
thing being compared.

SELF-CHECK THAT CAN FAIL, and it already caught my own bad reasoning. My first
version asserted that translating the phosphate 5 A must move it AWAY from
protein and reduce its contact count. It fired: 5 A along +x moved it CLOSER
(2.138 vs 2.698 A) with MORE contacts (6 vs 5), because the groove is a crowded
pocket and an arbitrary translation pushes the group INTO protein. The metric
was fine; my expectation was naive. The check now uses a displacement large
enough to be unambiguous -- 30 A must leave the protein entirely, giving a large
min-distance and ZERO contacts.
"""
import sys, glob, statistics as st
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import read_atoms_cif, aa_residues, frame_ca, kabsch

XT = '/Users/saifsyed08/work/structures/7dyn.cif'
R = '/Users/saifsyed08/work/ls6-pull/protenix_v2'
PH = ('O1P', 'O2P', 'O3P', 'OP1', 'OP2', 'OP3')
POLAR = lambda a: a[:1] in ('N', 'O')


def chains(x):
    cnt = {k: len(aa_residues(v)) for k, v in x.items()}
    m = max(cnt, key=cnt.get)
    return m, [k for k, n in cnt.items() if k != m and 8 <= n <= 12][-1]


def phosphate(x, pep):
    for rn in sorted(aa_residues(x[pep])):
        if x[pep][rn].get('name') in ('SEP', 'TPO', 'PTR'):
            return rn, x[pep][rn]
    raise LookupError('no phospho residue')


def protein_polar(x, skip, waters=False):
    """Polar heavy atoms. Waters EXCLUDED unless asked, and the phospho residue
    itself always excluded."""
    out = []
    for ch, rs in x.items():
        for rn, at in rs.items():
            nm = at.get('name', '')
            if (ch, rn) == skip:
                continue
            if nm == 'HOH' and not waters:
                continue
            if nm != 'HOH' and waters:
                continue
            for an, v in at.items():
                if an == 'name' or not isinstance(v, np.ndarray):
                    continue
                if POLAR(an):
                    out.append(v)
    return np.array(out)


def stats(ox, env, cut=3.6):
    d = np.linalg.norm(ox[:, None, :] - env[None, :, :], axis=2)
    return float(d.min()), int((d < cut).sum())


def main():
    x = read_atoms_cif(XT)
    xm, xp = chains(x)
    xrn, xr = phosphate(x, xp)
    xox = np.array([xr[a] for a in PH if a in xr])
    xenv = protein_polar(x, (xp, xrn))
    xwat = protein_polar(x, (xp, xrn), waters=True)
    print(__doc__)
    cmin, ccnt = stats(xox, xenv)
    wmin, wcnt = stats(xox, xwat)
    print('  SELF-CHECK')
    near = stats(xox + np.array([5.0, 0.0, 0.0]), xenv)
    far = stats(xox + np.array([30.0, 0.0, 0.0]), xenv)
    print('    crystal vs itself      : min %.3f A, %d contacts' % (cmin, ccnt))
    print('    phosphate shifted 5 A  : min %.3f A, %d contacts   '
          '(closer! the groove is crowded -- my first assert was wrong here)'
          % near)
    print('    phosphate shifted 30 A : min %.3f A, %d contacts' % far)
    assert far[0] > 10.0 and far[1] == 0, far
    print('    passes: leaving the protein gives a large distance and 0 '
          'contacts, so the metric is not inert.')
    print()
    print('  CRYSTAL 7DYN, phosphate P4')
    print('    to PROTEIN polar: min %.3f A, %d contacts < 3.6 A' % (cmin, ccnt))
    print('    to WATER        : min %.3f A, %d contacts < 3.6 A' % (wmin, wcnt))
    print()
    print('  %-20s %4s %14s %16s' % ('arm', 'n', 'min to protein', 'contacts <3.6'))
    for arm in ('g63_free_s202', 'g63_free_s303', 'g63_invariant', 'g63_tri_v2'):
        fs = sorted(glob.glob(R + '/' + arm + '/**/*.cif', recursive=True))
        if not fs:
            continue
        mn, ct = [], []
        for f in fs:
            p = read_atoms_cif(f)
            pm, pp = chains(p)
            fa, fb = frame_ca(p, pm), frame_ca(x, xm)
            sh = sorted(set(fa) & set(fb))
            assert len(sh) >= 120
            T = kabsch(np.array([fa[n] for n in sh]), np.array([fb[n] for n in sh]))
            prn, pr = phosphate(p, pp)
            pox = np.array([T(pr[a]) for a in PH if a in pr])
            # the prediction's OWN protein atoms, in the same frame
            pt = {c: {rn: {k: (T(v) if isinstance(v, np.ndarray) else v)
                           for k, v in at.items()} for rn, at in rs.items()}
                  for c, rs in p.items()}
            penv = protein_polar(pt, (pp, prn))
            a, b = stats(pox, penv)
            mn.append(a); ct.append(b)
        print('    %-18s %4d %7.3f+-%.3f %9.1f+-%.1f'
              % (arm, len(fs), st.mean(mn), st.pstdev(mn),
                 st.mean(ct), st.pstdev(ct)))
    print()
    print('    crystal reference    %4s %7.3f           %9d' % ('1', cmin, ccnt))


if __name__ == '__main__':
    main()
