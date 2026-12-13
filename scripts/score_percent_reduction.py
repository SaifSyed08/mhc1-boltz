#!/usr/bin/env python3
"""Percent error reduction per arm, with bootstrap CIs, on BOTH metrics.

One committed script so the percentages in the reports all come from one
computation. The two metrics are reported together on purpose: every restraint
result in this project is a large, significant reduction in the PHOSPHORUS
position error and a null on PEPTIDE CA RMSD, which is the metric GOAL.md is
written against. Quoting the first without the second overstates the work.

Percent reduction = 1 - mean(arm)/mean(free), bootstrapped over both arms
(n=10 each), so the CI reflects uncertainty in both means.
"""
import sys, glob, statistics as st
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import read_atoms_cif, score_one, exact_perm

X = '/Users/saifsyed08/work/structures/7dyn.cif'
R = '/Users/saifsyed08/work/ls6-pull/protenix_v2'
ARMS = (('202', 'g63_free_s202',
         (('g63_invariant', 'invariant (1 pair)'),
          ('g63_stack6', 'stack6 (6 pairs)'),
          ('g63_tri_v2', 'tri_v2 (ORACLE, 3 pairs)'))),
        ('303', 'g63_free_s303',
         (('g63_invariant_s303', 'invariant (1 pair)'),
          ('g63_stack6_s303', 'stack6 (6 pairs)'))))


def vals(d, k, x):
    return [score_one(read_atoms_cif(f), x, 4)[k]
            for f in sorted(glob.glob(R + '/' + d + '/**/*.cif', recursive=True))]


def pct(base, arm, B=20000, seed=0):
    rng = np.random.default_rng(seed)
    base, arm = np.asarray(base), np.asarray(arm)
    obs = 100 * (1 - arm.mean() / base.mean())
    v = [100 * (1 - rng.choice(arm, len(arm)).mean() / rng.choice(base, len(base)).mean())
         for _ in range(B)]
    return obs, float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


def main():
    x = read_atoms_cif(X)
    print(__doc__)
    for k, lab in (('pos_P', 'PHOSPHORUS position error'),
                   ('pep_ca_rmsd', 'PEPTIDE CA RMSD  <-- the GOAL metric')):
        print('  == %s ==' % lab)
        print('    %-28s %10s %22s %12s'
              % ('arm vs its own free', 'reduction', '95% CI', 'exact p'))
        for seed, base, arms in ARMS:
            bb = vals(base, k, x)
            assert len(bb) == 10, (base, len(bb))
            for arm, nm in arms:
                aa = vals(arm, k, x)
                if not aa:
                    continue
                assert len(aa) == 10, (arm, len(aa))
                o, lo, hi = pct(bb, aa)
                print('    s%s %-24s %+9.1f%% [%+7.1f, %+7.1f]%% %12.4g'
                      % (seed, nm, o, lo, hi, exact_perm(bb, aa)))
        print()


if __name__ == '__main__':
    main()
