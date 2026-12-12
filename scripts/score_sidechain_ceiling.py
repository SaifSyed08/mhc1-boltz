#!/usr/bin/env python3
"""THE HARD CEILING FOR ANY SIDE-CHAIN-ONLY METHOD.

Given the model's OWN backbone and CB for P4, scan the full (chi1, chi2) torus
and report the BEST phosphorus position reachable. No energy, no scoring, no
restraint -- pure reachability. This bounds every side-chain method at once:
physics refinement, rotamer search, a chi1 restraint, all of them.

  best ~ 0.3 A  -> the backbone is fine; a side-chain SCORING problem, solvable.
  best ~ 1.5 A  -> the backbone/CB is already too wrong; side-chain work is
                   capped there and the effort must go to the backbone.

Also reports, for calibration, the same scan done on the CRYSTAL's backbone,
which must come out near zero -- if it does not, the scan or the geometry is
broken, so that row is the self-check.
"""
import sys, glob, math, statistics as st
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import (read_atoms_cif, aa_residues, frame_ca, kabsch,
                                chains_of, PEP_LEN)

XTAL = '/Users/saifsyed08/work/structures/7dyn.cif'
R = '/Users/saifsyed08/work/ls6-pull/protenix_v2'
POS = 4
BACKBONE = {'name', 'N', 'CA', 'C', 'O', 'CB', 'OXT'}
STEP = 3.0            # degrees


def dihe(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def rot(axis_pt, axis_dir, pts, deg):
    k = axis_dir / np.linalg.norm(axis_dir)
    th = math.radians(deg); c, s = math.cos(th), math.sin(th)
    return {n: axis_pt + (p - axis_pt) * c + np.cross(k, p - axis_pt) * s
            + k * np.dot(k, p - axis_pt) * (1 - c) for n, p in pts.items()}


def residue(st_, chain, pos):
    nums = sorted(aa_residues(st_[chain]))
    assert len(nums) == PEP_LEN, len(nums)
    return nums[pos - 1], st_[chain][nums[pos - 1]]


def superpose(ps, pm, xs, xm):
    fa, fb = frame_ca(ps, pm), frame_ca(xs, xm)
    sh = sorted(set(fa) & set(fb))
    assert len(sh) >= 120, len(sh)
    return kabsch(np.array([fa[n] for n in sh]), np.array([fb[n] for n in sh]))


def scan(res, target_P):
    """Best |P - target| over the whole (chi1, chi2) torus, and where."""
    past_cb = [n for n in res if n not in BACKBONE]
    beyond_og = [n for n in past_cb if n != 'OG']
    assert 'OG' in past_cb and 'P' in beyond_og, (past_cb, beyond_og)
    best = (1e9, None, None)
    grid = np.arange(-180.0, 180.0, STEP)
    for d1 in grid:
        g1 = rot(res['CB'], res['CB'] - res['CA'],
                 {n: res[n] for n in past_cb}, d1)
        a = dict(res); a.update(g1)
        for d2 in grid:
            g2 = rot(a['OG'], a['OG'] - a['CB'],
                     {n: a[n] for n in beyond_og}, d2)
            e = float(np.linalg.norm(g2['P'] - target_P))
            if e < best[0]:
                best = (e, dihe(a['N'], a['CA'], a['CB'], a['OG']),
                        dihe(a['CA'], a['CB'], a['OG'], g2['P']))
    return best


def main():
    xs = read_atoms_cif(XTAL)
    xm, xp = chains_of(xs)
    xnum, xr = residue(xs, xp, POS)
    assert xr['name'] == 'SEP', xr['name']
    tP = xr['P']
    print(__doc__)
    print('grid step %.1f deg -> %d x %d poses per structure'
          % (STEP, 360 / STEP, 360 / STEP))
    print()
    # SELF-CHECK: the crystal's own backbone must reach ~0
    e, c1, c2 = scan({k: v for k, v in xr.items() if k != 'name'}, tP)
    print('  SELF-CHECK  crystal backbone -> best P error %.3f A '
          '(chi1 %+.1f, chi2 %+.1f)' % (e, c1, c2))
    assert e < 0.10, 'scan is broken: crystal cannot reach its own P (%.3f)' % e
    print('              passes: the scan can reach the answer when the '
          'backbone is right.')
    print()
    print('  %-20s %4s %10s %12s %12s' % ('arm', 'n', 'P err now',
                                          'BEST reachable', 'ceiling'))
    for arm in ('g63_free_s202', 'g63_free_s303', 'g63_tri_v2', 'g63_invariant'):
        fs = sorted(glob.glob(R + '/' + arm + '/**/*.cif', recursive=True))
        if not fs:
            print('  %-20s MISSING' % arm); continue
        now, bst = [], []
        for f in fs:
            ps = read_atoms_cif(f)
            pm, pp = chains_of(ps)
            T = superpose(ps, pm, xs, xm)
            pnum, praw = residue(ps, pp, POS)
            assert praw['name'] == 'SEP' and pnum == xnum, (f, praw['name'], pnum)
            pr = {n: T(v) for n, v in praw.items() if n != 'name'}
            now.append(float(np.linalg.norm(pr['P'] - tP)))
            bst.append(scan(pr, tP)[0])
        print('  %-20s %4d %10.3f %12.3f %11.1f%%' % (
            arm, len(fs), st.mean(now), st.mean(bst),
            100.0 * (st.mean(now) - st.mean(bst)) / st.mean(now)))
    print()
    print('  "ceiling" = the most any side-chain-only method could remove.')


if __name__ == '__main__':
    main()
