"""Total error budget per SAMPLE, then averaged -- not the square of the averages.

The decomposition identity holds per sample:

    |e_A[k]|^2 + |e_B[k]|^2 = 2|m[k]|^2 + 2|d[k]|^2

`decompose_midpoint.py` reports mean_k(|m[k]|) and mean_k(|d[k]|). Forming
2(mean(m)^2 + mean(d)^2) from those squares the MEANS, which by Jensen understates the true
mean total by 2(var(m) + var(d)) -- and understates it by DIFFERENT amounts for different arms,
because their sample spreads differ. Arm comparisons built that way are biased, not merely
shifted. This script computes total[k] per sample and averages that.

It also re-derives the total directly from |e_A[k]|^2 + |e_B[k]|^2 and asserts the two agree,
so the identity is checked on the real data rather than trusted.

Arm-to-arm differences are bootstrapped PAIRED over the shared sample index: arms sampled from
one seed on identical records receive the same noise stream, so per-sample differences cancel it.

`coupling` = sd(paired difference) / sqrt(var_A + var_B) reports how much that pairing bought.
It is an EFFICIENCY statistic, not a validity one. A paired bootstrap of per-sample differences
estimates mean(B) - mean(A) correctly even when the arms share no noise at all, because for
independent arms var(B - A) = var(A) + var(B) and the resampled differences carry exactly that
variance. Verified by simulation: two fully independent arms with unequal variances give 93.2%
coverage of the true difference at a nominal 95%, at coupling 0.982. So a coupling near 1.0 means
the pairing is not reducing the interval, NOT that the interval is wrong.
"""
import sys, argparse, numpy as np
sys.path.insert(0, "scripts/analysis")
sys.path.insert(0, "scripts")
from decompose_midpoint import components


def totals(root, arm, a, b):
    c = components(f"{root}/{arm}", a, b)
    m, d, eA, eB = c["m"], c["d"], c["eA"], c["eB"]
    t_md = 2.0 * (m ** 2 + d ** 2)
    t_e = eA ** 2 + eB ** 2
    gap = float(np.abs(t_md - t_e).max())
    if gap > 1e-6 * max(1.0, float(t_e.max())):
        raise RuntimeError(f"{arm}: identity violated by {gap:.3e}")
    return t_md, m, d, gap


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arms", required=True, help="comma-separated; the FIRST is the reference")
    ap.add_argument("--pair", default="4nny:4nnx")
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--boot", type=int, default=4000)
    args = ap.parse_args()
    x, y = args.pair.split(":")
    arms = args.arms.split(",")

    T, M, D = {}, {}, {}
    for arm in arms:
        T[arm], M[arm], D[arm], gap = totals(args.root, arm, x, y)
        print(f"[identity] {arm:52s} max|2(m^2+d^2) - (|eA|^2+|eB|^2)| = {gap:.2e}")

    n = min(len(T[a]) for a in arms)
    print(f"\npair {x}/{y}   n={n} samples\n")
    print(f"{'arm':52}{'mean total':>11}{'naive 2(mean m^2+mean d^2)':>27}{'understated by':>16}")
    for arm in arms:
        t = T[arm][:n]
        naive = 2.0 * (M[arm][:n].mean() ** 2 + D[arm][:n].mean() ** 2)
        print(f"{arm:52}{t.mean():11.4f}{naive:27.4f}{t.mean()-naive:+16.4f}")

    ref = arms[0]
    print(f"\nPAIRED differences against {ref} (negative = better), bootstrap {args.boot}x:")
    rng = np.random.default_rng(17)
    for arm in arms[1:]:
        dd = T[arm][:n] - T[ref][:n]
        sd_ind = float(np.sqrt(np.var(T[arm][:n], ddof=1) + np.var(T[ref][:n], ddof=1)))
        cpl = float(np.std(dd, ddof=1)) / sd_ind if sd_ind > 0 else float("nan")
        bs = np.array([dd[rng.integers(0, n, n)].mean() for _ in range(args.boot)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        verdict = "better" if hi < 0 else "WORSE" if lo > 0 else "not resolved"
        flag = "  (pairing gains little here)" if cpl > 0.85 else ""
        print(f"  {arm:50s} {dd.mean():+8.4f}  95% CI [{lo:+.4f}, {hi:+.4f}]  "
              f"coupling={cpl:.3f}  {verdict}{flag}")


if __name__ == "__main__":
    main()
