#!/usr/bin/env python3
"""MUTATION TEST for the torsion-scan geometry.

Twice in one session I shipped a self-check that could not fail: "scanning a
grid that contains 0 degrees reaches the starting structure" is the identity for
ANY axis, so it validates that 0 is on the grid and nothing else. An auditor
proved it by substituting wrong axes and watching the check still print 0.000.

A check is only worth quoting if it FIRES when the thing it checks is broken.
So: break the axes on purpose and require the check to fail. If a mutant passes,
the check is worthless and so is any number it was guarding.
"""
import sys, math, itertools
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import read_atoms_cif, chains_of

CORRECT = [('CA', 'CB', ('CG', 'CD', 'NE', 'CZ', 'NH1', 'NH2')),
           ('CB', 'CG', ('CD', 'NE', 'CZ', 'NH1', 'NH2')),
           ('CG', 'CD', ('NE', 'CZ', 'NH1', 'NH2')),
           ('CD', 'NE', ('CZ', 'NH1', 'NH2'))]
TIP = ('NE', 'CZ', 'NH1', 'NH2')
ALL = ('CB', 'CG', 'CD', 'NE', 'CZ', 'NH1', 'NH2')


def rot(ap, ad, pts, deg):
    k = ad / np.linalg.norm(ad)
    th = math.radians(deg); c, s = math.cos(th), math.sin(th)
    return {n: ap + (p - ap) * c + np.cross(k, p - ap) * s
            + k * np.dot(k, p - ap) * (1 - c) for n, p in pts.items()}


def apply_chis(at, chis, angles):
    cur = dict(at)
    for (a0, a1, mv), d in zip(chis, angles):
        cur.update(rot(cur[a0], cur[a1] - cur[a0], {n: cur[n] for n in mv}, d))
    return cur


def rigid_ok(at, chis, rng):
    """REAL check 1: a NON-ZERO rotation must preserve every bond length and
    every 1-3 angle inside the side chain. This fails for a wrong axis."""
    angles = [float(x) for x in rng.uniform(-170, 170, len(chis))]
    new = apply_chis(at, chis, angles)
    worst = 0.0
    for a, b in itertools.combinations(ALL, 2):
        d0 = float(np.linalg.norm(at[a] - at[b]))
        d1 = float(np.linalg.norm(new[a] - new[b]))
        # a true chi rotation changes 1-4+ distances but NEVER a bond (<1.8 A)
        if d0 < 1.8:
            worst = max(worst, abs(d1 - d0))
    return worst


def tip_recovers(at, chis, rng, n=4000):
    """REAL check 2: from a RANDOMLY PERTURBED starting rotamer, the scan must
    get back to the true tip. The grid no longer contains the answer at 0, so
    this cannot pass by the identity."""
    start = apply_chis(at, CORRECT, rng.uniform(-170, 170, 4))
    tgt = {n_: at[n_] for n_ in TIP}
    best = 1e9
    for _ in range(n):
        c = apply_chis(start, chis, rng.uniform(-180, 180, len(chis)))
        e = float(np.sqrt(np.mean([np.sum((c[n_] - tgt[n_]) ** 2) for n_ in TIP])))
        best = min(best, e)
    return best


def main():
    xs = read_atoms_cif('/Users/saifsyed08/work/structures/7dyn.cif')
    xm, _ = chains_of(xs)
    at = {k: v for k, v in xs[xm][62].items() if k != 'name'}
    assert xs[xm][62]['name'] == 'ARG'
    rng = np.random.default_rng(0)
    print(__doc__)
    MUT = {
        'CORRECT axes': CORRECT,
        # BENIGN BY CONSTRUCTION, kept as a control on the test itself:
        # rotating about -d by -theta equals rotating about +d by +theta, so
        # under a FULL 360 deg scan a reversed axis spans the identical set.
        # A test that flagged this would be flagging a non-difference.
        'axis 1 reversed (benign control)':
            [('CB', 'CA', CORRECT[0][2])] + CORRECT[1:],
        'axis 2 wrong (CB->CD)': [CORRECT[0], ('CB', 'CD', CORRECT[1][2])] + CORRECT[2:],
        'axis 4 wrong (CD->CZ)': CORRECT[:3] + [('CD', 'CZ', CORRECT[3][2])],
        'moving set wrong (CG left behind)':
            [('CA', 'CB', ('CD', 'NE', 'CZ', 'NH1', 'NH2'))] + CORRECT[1:],
    }
    print('  %-36s %12s %14s' % ('variant', 'bond drift', 'tip recovery'))
    res = {}
    for nm, chis in MUT.items():
        b = rigid_ok(at, chis, np.random.default_rng(1))
        t = tip_recovers(at, chis, np.random.default_rng(2))
        res[nm] = (b, t)
        print('  %-36s %9.4f A %11.3f A %s' % (
            nm, b, t, 'ok' if nm in ('CORRECT axes',
                                      'axis 1 reversed (benign control)') else
            ('CAUGHT' if (b > 0.01 or t > 1.0) else '*** MISSED ***')))
    print()
    b0, t0 = res['CORRECT axes']
    assert b0 < 1e-6, 'correct axes break bonds: %.4g' % b0
    BENIGN = {'CORRECT axes', 'axis 1 reversed (benign control)'}
    missed = [k for k, (b, t) in res.items()
              if k not in BENIGN and b <= 0.01 and t <= 1.0]
    ctl = res['axis 1 reversed (benign control)']
    assert ctl[0] < 1e-6 and ctl[1] < 1.0, \
        'the benign control should behave like the correct axes: %s' % (ctl,)
    print('  correct axes: bond drift %.2e A, tip recovered to %.3f A' % (b0, t0))
    if missed:
        print('  *** these mutants were NOT caught: %s' % missed)
        print('  -> the checks are too weak to license the Arg62 number.')
        sys.exit(1)
    print('  All %d genuine mutants caught; the benign control behaved like the'
          % (len(MUT) - 2))
    print('  correct axes, as its algebra requires. Validated by failure,')
    print('  not by a tautology, so the Arg62 reachability number can be quoted.')


if __name__ == '__main__':
    main()
