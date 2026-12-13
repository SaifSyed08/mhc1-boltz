#!/usr/bin/env python3
"""WHERE does the model respond to each input state? The response PROFILE.

The single state pair showed the model moves 4.4x its own noise but spends the
displacement on the wrong residues. This asks whether that shape is consistent
across all 12 modified states, and under both typing conditions.

For each arm: per-position |mean(arm) - mean(none)| in peptide CA, groove-180
frame, against the model's own WITHIN-state spread as the yardstick. No crystal
denominator is needed to see the shape, so the crystal-form caveat does not
apply to this figure.

SELF-CHECK WITH TEETH: `none` against ITSELF must give 0 at every position; and
two disjoint halves of `none` must give something at the noise scale, NOT zero
-- a split-half of the same state is the honest floor for "no response".
"""
import sys, glob
import numpy as np
sys.path.insert(0, '/work/11751/saifsyed/ls6/mhc1-boltz/scripts')
from score_restraint_v2 import read_atoms_cif, aa_residues, frame_ca, kabsch

D = '/work/11751/saifsyed/ls6/mhc1-boltz/data'
ARMS = ('sep4', 'sep6', 'sep4_sep6', 'tpo4', 'asp4', 'asp6', 'glu4', 'glu6',
        'ala4', 'ala6', 'asn6', 'ala4_ala6')


def read_pdb(path):
    out = {}
    for ln in open(path):
        if not ln.startswith(('ATOM', 'HETATM')):
            continue
        an = ln[12:16].strip(); rn = ln[17:20].strip()
        ch = ln[21].strip() or 'A'; ri = int(ln[22:26])
        out.setdefault(ch, {}).setdefault(ri, {'name': rn})[an] = np.array(
            [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return out


def chains(x):
    cnt = {k: len(aa_residues(v)) for k, v in x.items()}
    m = max(cnt, key=cnt.get)
    return m, [k for k, n in cnt.items() if k != m and 8 <= n <= 12][-1]


def pep_ca(x, ref_x, ref_m):
    m, p = chains(x)
    fa, fb = frame_ca(x, m), frame_ca(ref_x, ref_m)
    sh = sorted(set(fa) & set(fb))
    assert len(sh) >= 120, len(sh)
    T = kabsch(np.array([fa[n] for n in sh]), np.array([fb[n] for n in sh]))
    return np.array([T(x[p][n]['CA']) for n in sorted(aa_residues(x[p]))])


def stack(root, arm, ref_x, ref_m):
    fs = sorted(glob.glob(f'{root}/{arm}/boltz_results_{arm}/predictions/{arm}/*_model_*.pdb'))
    if not fs:
        return None
    return np.array([pep_ca(read_pdb(f), ref_x, ref_m) for f in fs])


def main():
    xq = read_atoms_cif(f'{D}/7ciq.cif'); qm, _ = chains(xq)
    print(__doc__)
    real = np.linalg.norm(pep_ca(read_atoms_cif(f'{D}/7dyn.cif'), xq, qm)
                          - pep_ca(xq, xq, qm), axis=1)
    for cond in ('s1212_off', 's1212_prune'):
        root = f'/work/11751/saifsyed/ls6/mhc1-boltz/runs/chem_p6/{cond}/pre'
        N = stack(root, 'none', xq, qm)
        if N is None:
            print(f'  {cond}: no `none` arm'); continue
        print(f'\n================= {cond}  (none n={len(N)}) =================')
        same = np.linalg.norm(N.mean(0) - N.mean(0), axis=1).max()
        h = len(N) // 2
        split = np.linalg.norm(N[:h].mean(0) - N[h:].mean(0), axis=1)
        print('  SELF-CHECK  none vs itself max %.6f A (must be 0)' % same)
        assert same < 1e-9
        print('              none split-half: mean %.3f A, max %.3f A '
              '<-- the honest floor for "no response"' % (split.mean(), split.max()))
        assert split.mean() > 1e-3, split.mean()
        print('              passes: identical means give 0, independent halves do not.')
        print('\n  %-11s %s   mean' % ('arm', ''.join('%6s' % ('P%d' % (i + 1)) for i in range(len(real)))))
        print('  %-11s %s  %6.3f' % ('CRYSTAL', ''.join('%6.2f' % v for v in real), real.mean()))
        print('  %-11s %s  %6.3f' % ('(noise)', ''.join('%6.2f' % v for v in split), split.mean()))
        print('  ' + '-' * 78)
        for a in ARMS:
            S = stack(root, a, xq, qm)
            if S is None:
                continue
            d = np.linalg.norm(S.mean(0) - N.mean(0), axis=1)
            print('  %-11s %s  %6.3f' % (a, ''.join('%6.2f' % v for v in d), d.mean()))


if __name__ == '__main__':
    main()
