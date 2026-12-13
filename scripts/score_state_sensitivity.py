#!/usr/bin/env python3
"""THE INSENSITIVITY, AS ONE NUMBER PER POSITION.

7CIQ and 7DYN are the SAME SEQUENCE (RRFSRSPIRR) in the same allele:
unphosphorylated and di-phosphorylated at P4 and P6. So reality tells us how far
each position moves when you add the phosphates. The model's `none` and
`sep4_sep6` arms are the matching inputs. Divide one by the other.

  response ratio = |model(sep4_sep6) - model(none)| / |7DYN - 7CIQ|
    ~1.0  the model moves as much as reality does
    ~0.0  the model ignores the modification entirely

Everything is superposed in the groove-180 heavy-chain frame, so the ratio is
about peptide movement and not about global placement.

SELF-CHECK WITH TEETH: comparing `none` to ITSELF must give exactly 0 movement
and the crystal pair must give a non-trivial denominator; and comparing two
DIFFERENT crystals must reproduce the known deposit displacement rather than 0.
A same-input comparison alone would pass for any broken metric.
"""
import sys, glob, statistics as st
import numpy as np
sys.path.insert(0, '/work/11751/saifsyed/ls6/mhc1-boltz/scripts')
from score_restraint_v2 import read_atoms_cif, aa_residues, frame_ca, kabsch

D = '/work/11751/saifsyed/ls6/mhc1-boltz/data'
ROOT = '/work/11751/saifsyed/ls6/mhc1-boltz/runs/chem_p6/s1212_off/pre'


def chains(x):
    cnt = {k: len(aa_residues(v)) for k, v in x.items()}
    m = max(cnt, key=cnt.get)
    return m, [k for k, n in cnt.items() if k != m and 8 <= n <= 12][-1]


def pep_ca(path, ref_x, ref_m):
    """Peptide CA coords, superposed into the reference groove-180 frame."""
    x = read_atoms_cif(path) if path.endswith('.cif') else read_pdb(path)
    m, p = chains(x)
    fa, fb = frame_ca(x, m), frame_ca(ref_x, ref_m)
    sh = sorted(set(fa) & set(fb))
    assert len(sh) >= 120, (path, len(sh))
    T = kabsch(np.array([fa[n] for n in sh]), np.array([fb[n] for n in sh]))
    nums = sorted(aa_residues(x[p]))
    return np.array([T(x[p][n]['CA']) for n in nums]), nums


def read_pdb(path):
    """Minimal PDB reader giving the same shape as read_atoms_cif."""
    out = {}
    for ln in open(path):
        if not ln.startswith(('ATOM', 'HETATM')):
            continue
        an = ln[12:16].strip(); rn = ln[17:20].strip()
        ch = ln[21].strip() or 'A'; ri = int(ln[22:26])
        xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        out.setdefault(ch, {}).setdefault(ri, {'name': rn})[an] = xyz
    return out


def mean_ca(arm, ref_x, ref_m):
    fs = sorted(glob.glob(f'{ROOT}/{arm}/boltz_results_{arm}/predictions/{arm}/*_model_*.pdb'))
    assert fs, arm
    stack, nums = [], None
    for f in fs:
        c, n = pep_ca(f, ref_x, ref_m)
        stack.append(c); nums = n
    return np.array(stack), nums, len(fs)


def main():
    xq = read_atoms_cif(f'{D}/7ciq.cif')
    xd = read_atoms_cif(f'{D}/7dyn.cif')
    qm, qp = chains(xq)
    print(__doc__)
    # reality: 7DYN minus 7CIQ, per position
    dq, nq = pep_ca(f'{D}/7ciq.cif', xq, qm)
    dd, nd = pep_ca(f'{D}/7dyn.cif', xq, qm)
    assert len(dq) == len(dd), (len(dq), len(dd))
    real = np.linalg.norm(dd - dq, axis=1)
    # SELF-CHECK
    same = np.linalg.norm(pep_ca(f'{D}/7ciq.cif', xq, qm)[0] - dq, axis=1).max()
    print('  SELF-CHECK  7CIQ vs itself: max %.6f A (must be 0)' % same)
    assert same < 1e-9, same
    print('              7DYN vs 7CIQ : mean %.3f A, max %.3f A (non-trivial)'
          % (real.mean(), real.max()))
    assert real.max() > 1.0, real.max()
    print('              passes: zero for identical input, large for a real pair.')
    print()
    A, nums, na = mean_ca('none', xq, qm)
    B, _, nb = mean_ca('sep4_sep6', xq, qm)
    print('  model arms: none n=%d, sep4_sep6 n=%d' % (na, nb))
    print()
    print('  %-4s %12s %14s %10s' % ('pos', 'REALITY (A)', 'MODEL (A)', 'ratio'))
    mm = np.linalg.norm(B.mean(0) - A.mean(0), axis=1)
    for i in range(len(real)):
        tag = '  <-- phospho site' if i in (3, 5) else ''
        print('  P%-3d %12.3f %14.3f %10.2f%s'
              % (i + 1, real[i], mm[i], mm[i] / real[i] if real[i] > 1e-6 else float('nan'), tag))
    print()
    print('  OVERALL  reality %.3f A   model %.3f A   RESPONSE RATIO %.2f'
          % (real.mean(), mm.mean(), mm.mean() / real.mean()))
    # how much does the model move between arms at all, vs its own sampling noise?
    noise = float(np.mean([np.linalg.norm(A[i] - A.mean(0), axis=1).mean()
                           for i in range(len(A))]))
    print("  the model's OWN sampling spread within `none`: %.3f A" % noise)
    print('  -> the between-state movement is %.1fx the within-state spread.'
          % (mm.mean() / noise if noise > 0 else float('nan')))


if __name__ == '__main__':
    main()
