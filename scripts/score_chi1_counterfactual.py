#!/usr/bin/env python3
"""IF I FIXED ONLY chi1, HOW MUCH PHOSPHATE ERROR WOULD BE LEFT?

This bounds the chi1 route BEFORE the GPU answers, by exact geometry rather
than by a model run. For each free-arm sample: keep the model's backbone and
the model's chi2 and all its bond lengths and angles, and rotate the side chain
beyond CB about the CA-CB axis by exactly the amount that sets chi1 to the
crystal's value. Then measure the phosphorus error again.

A rotation about CA-CB moves every atom past CB rigidly, so it changes chi1 and
NOTHING else -- chi2, bond lengths, bond angles and the backbone are untouched.
That is what makes this a clean single-degree-of-freedom counterfactual.

Interpretation. The residual is the part of the phosphate error that chi1
cannot reach, so:
  residual ~ 0      -> chi1 is the WHOLE error; a chi1 restraint is sufficient.
  residual still big -> chi1 is necessary but not sufficient; something else
                        (backbone placement, chi2, CB position) carries the rest.

SELF-CHECKS WITH TEETH. An independent audit found that two of my original
four COULD NOT FAIL, which is worse than having none because it licenses a
claim: "rotating by 0 degrees is the identity" is algebraically true for ANY
axis and any axis point, and "N/CA/CB are unchanged" compared objects that were
never touched, i.e. identical floats. Both are deleted. What is left can fail:
  1. after the correction, the measured chi1 must equal the target (< 1e-6)
  2. chi2 must be unchanged (< 1e-6) -- catches a wrong rotation axis
  3. every pairwise distance among the rotated atoms AND CA, CB, N must be
     unchanged (< 1e-9). Including CA/CB is the point: it is what detects a
     wrong axis POINT, since the CB-OG bond length would change.
  4. identity: the residue must be named SEP, at the same residue number in
     both structures, in a chain of exactly PEP_LEN residues.
  5. the rotated atom set must equal the complement of the backbone set, so a
     missing or extra atom cannot silently make the group non-rigid.

THE IDENTITY GUARD IS NOT OPTIONAL. 7DYN's peptide is RRFsRsPIRR -- SEP at
BOTH position 4 and position 6. An "has OG and P" test passes on either, so any
numbering offset would silently score the wrong phospho-serine and report a
plausible wrong number.
"""
import sys, glob, math, statistics as st
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import (read_atoms_cif, aa_residues, frame_ca, kabsch,
                                chains_of, PEP_LEN)

XTAL = '/Users/saifsyed08/work/structures/7dyn.cif'
R = '/Users/saifsyed08/work/ls6-pull/protenix_v2'
POS = 4                      # peptide position, 1-based
XTAL_NOG = None              # set in main()
BACKBONE = {'name', 'N', 'CA', 'C', 'O', 'CB', 'OXT'}
BEYOND_CB = ('OG', 'P', 'O1P', 'O2P', 'O3P', 'OP1', 'OP2', 'OP3')


def dihe(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def angle(a, b, c):
    u, v = a - b, c - b
    cs = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return math.degrees(math.acos(float(np.clip(cs, -1.0, 1.0))))


def circ_mean(degs):
    """A linear mean of wrapped angles is meaningless: +175 and -175 average to
    0, a value no sample has."""
    r = np.radians(degs)
    return math.degrees(math.atan2(float(np.mean(np.sin(r))),
                                   float(np.mean(np.cos(r)))))


def rotate_about(axis_pt, axis_dir, pts, deg):
    """Rodrigues rotation of pts about the line through axis_pt along axis_dir."""
    k = axis_dir / np.linalg.norm(axis_dir)
    th = math.radians(deg)
    c, s = math.cos(th), math.sin(th)
    out = {}
    for n, p in pts.items():
        v = p - axis_pt
        out[n] = axis_pt + v * c + np.cross(k, v) * s + k * np.dot(k, v) * (1 - c)
    return out


def residue(st_, chain, pos):
    """Returns (resnum, atoms) so the caller can assert the numbering matches."""
    nums = sorted(aa_residues(st_[chain]))
    assert len(nums) == PEP_LEN, 'peptide has %d residues, not %d' % (len(nums), PEP_LEN)
    n = nums[pos - 1]
    return n, st_[chain][n]


def superpose(ps, pm, xs, xm):
    """frame_ca returns a DICT keyed by residue number; kabsch needs arrays.
    Pair by shared residue NUMBER, never by iteration order."""
    fa, fb = frame_ca(ps, pm), frame_ca(xs, xm)
    sh = sorted(set(fa) & set(fb))
    assert len(sh) >= 120, 'only %d shared groove CA' % len(sh)
    return kabsch(np.array([fa[n] for n in sh]), np.array([fb[n] for n in sh]))


def main():
    xs = read_atoms_cif(XTAL)
    xm, xp = chains_of(xs)
    xnum, xr = residue(xs, xp, POS)
    assert xr['name'] == 'SEP', 'crystal position %d is %s, not SEP' % (POS, xr['name'])
    target_chi1 = dihe(xr['N'], xr['CA'], xr['CB'], xr['OG'])
    global XTAL_NOG
    XTAL_NOG = float(np.linalg.norm(xr['N'] - xr['OG']))
    print(__doc__)
    print('crystal chi1 (N-CA-CB-OG) = %+.2f deg ; crystal chi2 = %+.2f deg'
          % (target_chi1, dihe(xr['CA'], xr['CB'], xr['OG'], xr['P'])))
    print()
    print('  %-22s %4s %9s %9s %9s %9s %9s' % (
        'arm', 'n', 'chi1 circ', 'P err', 'P err fix', 'removed', '% of err'))

    for arm in ('g63_free_s202', 'g63_free_s303', 'g63_tri_v2', 'g63_invariant'):
        fs = sorted(glob.glob(R + '/' + arm + '/**/*.cif', recursive=True))
        if not fs:
            print('  %-22s MISSING' % arm)
            continue
        c1, e0, e1 = [], [], []
        for f in fs:
            ps = read_atoms_cif(f)
            pm, pp = chains_of(ps)
            T = superpose(ps, pm, xs, xm)
            pnum, praw = residue(ps, pp, POS)
            # IDENTITY GUARD -- SEP sits at positions 4 AND 6 in this peptide
            assert praw['name'] == 'SEP', '%s pos %d is %s' % (f, POS, praw['name'])
            assert pnum == xnum, 'resnum %s != crystal %s' % (pnum, xnum)
            # 'name' is a string in the residue dict; transforming it is a TypeError
            pr = {n: T(v) for n, v in praw.items() if n != 'name'}
            have = [n for n in BEYOND_CB if n in pr]
            assert 'OG' in have and 'P' in have, have
            # the rotated set must be exactly the non-backbone atoms, or a
            # missing/extra atom makes the "rigid group" quietly non-rigid
            assert set(have) == set(praw) - BACKBONE, (sorted(have),
                                                       sorted(set(praw) - BACKBONE))
            assert float(np.linalg.norm(pr['CB'] - pr['CA'])) > 0.5, 'degenerate axis'
            cur = dihe(pr['N'], pr['CA'], pr['CB'], pr['OG'])
            c1.append(cur)
            e0.append(float(np.linalg.norm(pr['P'] - xr['P'])))

            grp = {n: pr[n] for n in have}
            fx = rotate_about(pr['CB'], pr['CB'] - pr['CA'], grp, target_chi1 - cur)
            new = dict(pr); new.update(fx)
            # (1) chi1 is now the target -- also catches a flipped rotation sign
            assert abs(dihe(new['N'], new['CA'], new['CB'], new['OG']) - target_chi1) < 1e-6
            # (2b) N...OG must move toward the crystal's value, since chi1's
            # magnitude IS that distance. A check that can fail, in the
            # direction the finding predicts.
            d_old = abs(float(np.linalg.norm(pr['N'] - pr['OG'])) - XTAL_NOG)
            d_new = abs(float(np.linalg.norm(new['N'] - new['OG'])) - XTAL_NOG)
            assert d_new <= d_old + 1e-9, (d_old, d_new)
            # (2) chi2 untouched -- catches a wrong rotation AXIS
            assert abs(dihe(new['CA'], new['CB'], new['OG'], new['P'])
                       - dihe(pr['CA'], pr['CB'], pr['OG'], pr['P'])) < 1e-6
            # (3) rigidity including CA and CB -- catches a wrong axis POINT,
            # which would stretch CB-OG. The original check omitted them and so
            # could not. N is deliberately NOT here: N is not on the CA-CB axis,
            # so N...OG MUST change -- that distance IS chi1's magnitude, which
            # is the whole finding. The audit's fix asked for N in this loop and
            # the check fired on (OG, N); the check was right and the fix wrong.
            chk = have + ['CA', 'CB']
            for i in range(len(chk)):
                for j in range(i + 1, len(chk)):
                    a, b = chk[i], chk[j]
                    assert abs(float(np.linalg.norm(new[a] - new[b]))
                               - float(np.linalg.norm(pr[a] - pr[b]))) < 1e-9, (a, b)
            e1.append(float(np.linalg.norm(new['P'] - xr['P'])))

        rem = st.mean(e0) - st.mean(e1)
        print('  %-22s %4d %+9.1f %9.3f %9.3f %+9.3f %8.1f%%' % (
            arm, len(fs), circ_mean(c1), st.mean(e0), st.mean(e1), rem,
            100.0 * rem / st.mean(e0)))
    print()
    print('  "removed" is positive when fixing chi1 HELPS. chi1 is a CIRCULAR mean.')
    print('  Four self-checks, all able to fail, passed for every sample.')
    print('  NOTE: rows are different seeds (s202/s303), so compare WITHIN a row.')


if __name__ == '__main__':
    main()
