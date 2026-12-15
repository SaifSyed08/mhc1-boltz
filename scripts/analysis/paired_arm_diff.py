"""Compare two arms by their PAIRED per-sample difference, not by differencing two RMSEs.

Both arms sampled with BOLTZ_KEYED_NOISE=1 and the same seed receive the SAME noise field on
every shared atom, so sample k of arm A and sample k of arm B are a matched pair. Their
per-sample difference cancels the sampling noise common to both.

Why this matters here: `ft` and `diff` differ by 0.013 A on the sampled displacement error, while
SE(RMSE) ~ sd/sqrt(50) is 0.060-0.081 A. Differencing two RMSEs is 5-6x under-powered and cannot
resolve it in either noise regime (RESULT_keyed_noise_splits_the_project_in_two.md). The pairing
is what makes 0.013 A reachable -- the same device that let a 13-step training trace resolve
-0.21 A.

THE PAIRING IS CHECKED, NOT ASSUMED. If the two arms were sampled independently, the paired
difference has sd ~ sqrt(sd_A^2 + sd_B^2); if they share a noise field it is much smaller. The
ratio is printed as `coupling`: it says how much precision the pairing bought, and is NOT a
validity test. The interval holds either way -- for independent arms var(B-A) = var(A)+var(B),
exactly what the resampled differences carry (simulation: 93.2% coverage at nominal 95% for two
independent arms with unequal variances, coupling 0.982).
"""
import sys, argparse, numpy as np
sys.path.insert(0, "scripts")
import score_state_contrast as S


def per_sample_err(arm, a, b):
    """(n,) displacement error per sample, plus the truth displacement, in one common frame."""
    ra, rb = S.Rec(a, arm), S.Rec(b, arm)
    for r in (ra, rb):
        ok, msg = r.order_ok()
        if not ok:
            raise RuntimeError(f"{r.pid}: atom order unverified ({msg})")
    ga, gb = ra.groove_map(), rb.groove_map()
    sg = sorted(set(ga) & set(gb))
    GA = np.array([ga[k] for k in sg]); GB = np.array([gb[k] for k in sg])
    ref = ra.true[GA]
    TB = S.kabsch(rb.true[GB], ref)
    pa, pb = S.peptide_map(ra), S.peptide_map(rb)
    sp = sorted(set(pa) & set(pb))
    PA = np.array([pa[k] for k in sp]); PB = np.array([pb[k] for k in sp])
    npos = len(sp)
    d_true = TB(rb.true[PB]) - ra.true[PA]
    n = min(len(ra.pred), len(rb.pred))
    A = np.stack([S.kabsch(ra.pred[k][GA], ref)(ra.pred[k][PA]) for k in range(n)])
    B = np.stack([S.kabsch(rb.pred[k][GB], ref)(rb.pred[k][PB]) for k in range(n)])
    e = (B - A) - d_true
    return np.sqrt((e ** 2).sum((1, 2)) / npos), npos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm-a", required=True)
    ap.add_argument("--arm-b", required=True)
    ap.add_argument("--pair", default="4nny:4nnx")
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--boot", type=int, default=4000)
    a = ap.parse_args()
    x, y = a.pair.split(":")

    ea, npos = per_sample_err(f"{a.root}/{a.arm_a}", x, y)
    eb, _ = per_sample_err(f"{a.root}/{a.arm_b}", x, y)
    n = min(len(ea), len(eb))
    ea, eb = ea[:n], eb[:n]
    d = eb - ea

    sd_ind = float(np.sqrt(np.var(ea, ddof=1) + np.var(eb, ddof=1)))
    sd_obs = float(np.std(d, ddof=1))
    coupling = sd_obs / sd_ind if sd_ind > 0 else float("nan")

    print(f"pair {x}/{y}   n={n} matched samples, {npos} peptide CA")
    print(f"  {a.arm_a:44s} RMSE {np.sqrt((ea**2).mean()):.4f}  mean {ea.mean():.4f}")
    print(f"  {a.arm_b:44s} RMSE {np.sqrt((eb**2).mean()):.4f}  mean {eb.mean():.4f}")
    print(f"\n  unpaired difference of RMSEs : "
          f"{np.sqrt((eb**2).mean()) - np.sqrt((ea**2).mean()):+.4f} A")
    print(f"  SE if treated as independent : {sd_ind/np.sqrt(n):.4f} A")
    print(f"\n  PAIRING CHECK  sd(paired diff)={sd_obs:.4f}  sd(independent-expected)={sd_ind:.4f}"
          f"  coupling={coupling:.3f}")
    if coupling > 0.85:
        print("  note: coupling near 1 -- these arms share little or no noise field, so the")
        print("     pairing buys no precision here. The interval below is still VALID (for")
        print("     independent arms var(B-A) = var(A)+var(B), which the resampled differences")
        print("     carry); it is simply no tighter than the unpaired SE above.")
    else:
        print(f"  ok  the pairing removes {100*(1-coupling):.0f}% of the independent spread")

    rng = np.random.default_rng(11)
    bs = np.array([d[rng.integers(0, n, n)].mean() for _ in range(a.boot)])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"\n  PAIRED mean(b - a) = {d.mean():+.4f} A   95% CI [{lo:+.4f}, {hi:+.4f}]"
          f"   SE {sd_obs/np.sqrt(n):.4f}")
    print(f"  samples where b is better: {int((d < 0).sum())}/{n}")
    print(f"  verdict: {'b better' if hi < 0 else 'a better' if lo > 0 else 'NOT RESOLVED at 95%'}")


if __name__ == "__main__":
    main()
