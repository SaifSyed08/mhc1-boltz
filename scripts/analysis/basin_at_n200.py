#!/usr/bin/env python3
"""Is the 7CIR basin reachable at n=200?  Executes reports/PREREG_7cir_basin_at_n200.md.

Every criterion, threshold and interval here was fixed in that pre-registration
BEFORE any of the 200 samples existed, and amendment 1 (four blocks of 50 at four
distinct BOLTZ_SEEDs) was written before the blocks ran. Anything this script
prints that is not in the pre-registration is labelled POST HOC.

  B0  chemistry   covalent-bond gate, scripts/check_chem_validity.py `violations`
  B1  assignment  rmsd(sample, A) < rmsd(sample, B)        PRIMARY, no threshold
  B2  accuracy    rmsd(sample, A) <= 1.10 A                threshold from 7DYN, not from A
  B3  strict      B1 and B2

Frame: scripts/score_state_contrast.py exactly -- shared groove CA, ref = A's
truth groove, every sample mapped in through its own groove fit. Reuses
cross_error_matrix.matrix so there is ONE frame construction in the project.

Usage:
  python scripts/analysis/basin_at_n200.py --a 7cir --b 7dyn \
      --arms capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216,...
"""
import sys
import argparse

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import numpy as np                              # noqa: E402
from cross_error_matrix import matrix            # noqa: E402

B2_THRESHOLD = 1.10          # prereg; from 7DYN's 0.982 mean, rounded up
BOOTS = 10000                # prereg
PCT = (5, 95)                # prereg


def jeffreys(k, n, level=0.95):
    """Beta(k+1/2, n-k+1/2) equal-tailed interval. Defined at k=0 and k=n."""
    from scipy.stats import beta
    lo = 0.0 if k == 0 else float(beta.ppf((1 - level) / 2, k + 0.5, n - k + 0.5))
    hi = 1.0 if k == n else float(beta.ppf(1 - (1 - level) / 2, k + 0.5, n - k + 0.5))
    return lo, hi


def chem_ok(rid, arm_dir, n):
    """Per-sample covalent-bond pass/fail. True = intact."""
    from check_chem_validity import read_dump, violations
    out = np.zeros(n, dtype=bool)
    for k in range(n):
        try:
            out[k] = not violations(read_dump(rid, arm_dir, k))
        except Exception as exc:                                  # noqa: BLE001
            print(f"   !! {rid} sample {k}: gate could not run ({exc}); counted as FAIL")
            out[k] = False
    return out


def rate(mask, label, gate=None):
    if gate is None:
        k, n = int(mask.sum()), int(mask.size)
    else:
        k, n = int((mask & gate).sum()), int(gate.sum())
    if n == 0:
        return f"{label:28s}  n=0, nothing passed the gate; no rate reported"
    lo, hi = jeffreys(k, n)
    return f"{label:28s}  {k:4d}/{n:<4d} = {k / n:6.3f}   Jeffreys 95% [{lo:.4f}, {hi:.4f}]"


def best_of_n_fast(vals, boots=BOOTS, seed=0):
    """E[min over N draws WITHOUT replacement], N = 1..len(vals), as pre-registered.

    Computed by permutation: the minimum of the first N entries of a uniform
    random permutation IS the minimum of N draws without replacement, so the
    marginal distribution at every N is exactly the pre-registered one, and one
    permutation yields the whole curve instead of 200 separate resamples. The
    points along a curve are correlated by construction, which is what a curve
    should be; the 5-95 band at each N is the correct marginal band."""
    rng = np.random.default_rng(seed)
    v = np.asarray(vals, dtype=float)
    tot = len(v)
    run = np.empty((boots, tot))
    for b in range(boots):
        run[b] = np.minimum.accumulate(v[rng.permutation(tot)])
    return [(N + 1, float(run[:, N].mean()),
             float(np.percentile(run[:, N], PCT[0])),
             float(np.percentile(run[:, N], PCT[1]))) for N in range(tot)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--arms", required=True, help="comma-separated arm dirs, one per seed block")
    ap.add_argument("--a", default="7cir")
    ap.add_argument("--b", default="7dyn")
    ap.add_argument("--no-chem", action="store_true", help="skip the B0 gate (prints raw only)")
    args = ap.parse_args()

    arms = [s.strip() for s in args.arms.split(",") if s.strip()]
    print(__doc__)
    print(f"A = {args.a} (the record whose own basin is in question)")
    print(f"B = {args.b} (the state the model collapses onto)")
    print(f"blocks = {len(arms)}")

    blocks = []
    for arm in arms:
        arm_dir = args.root.rstrip("/") + "/" + arm
        m = matrix(arm_dir, args.a, args.b)
        gA = None if args.no_chem else chem_ok(args.a, arm_dir, m["n"])
        gB = None if args.no_chem else chem_ok(args.b, arm_dir, m["n"])
        blocks.append({"arm": arm, "m": m, "gA": gA, "gB": gB})
        print(f"  {arm}: n={m['n']}, n_pos={m['n_pos']}, |D|xtal={m['d_xtal']:.3f}"
              + ("" if gA is None else f", A intact {int(gA.sum())}/{m['n']}, "
                                       f"B intact {int(gB.sum())}/{m['n']}"))

    dx = {b["m"]["d_xtal"] for b in blocks}
    if max(dx) - min(dx) > 1e-6:
        raise RuntimeError(f"blocks disagree on the crystal separation: {dx}. "
                           "They are not the same pair; refusing to pool.")
    npos = {b["m"]["n_pos"] for b in blocks}
    if len(npos) != 1:
        raise RuntimeError(f"blocks disagree on scored peptide positions: {npos}; refusing to pool.")

    AA = np.concatenate([b["m"]["AA"] for b in blocks])
    AB = np.concatenate([b["m"]["AB"] for b in blocks])
    BB = np.concatenate([b["m"]["BB"] for b in blocks])
    BA = np.concatenate([b["m"]["BA"] for b in blocks])
    gateA = None if args.no_chem else np.concatenate([b["gA"] for b in blocks])
    gateB = None if args.no_chem else np.concatenate([b["gB"] for b in blocks])
    N = len(AA)

    b1 = AA < AB
    b2 = AA <= B2_THRESHOLD
    b3 = b1 & b2

    print()
    print("=" * 94)
    print(f"1. SUCCESS PROBABILITIES   N = {N} delivered   (prereg asked for 200)")
    print(f"   crystal separation |D| = {blocks[0]['m']['d_xtal']:.3f} A over "
          f"{blocks[0]['m']['n_pos']} peptide Ca")
    print()
    print("   RAW")
    for lbl, msk in (("B1 assignment (PRIMARY)", b1), ("B2 accuracy <= %.2f A" % B2_THRESHOLD, b2),
                     ("B3 strict (B1 and B2)", b3)):
        print("   " + rate(msk, lbl))
    if gateA is not None:
        print()
        print(f"   B0-GATED  (chemically intact {int(gateA.sum())}/{N} = {gateA.mean():.3f})")
        for lbl, msk in (("B1 assignment (PRIMARY)", b1), ("B2 accuracy <= %.2f A" % B2_THRESHOLD, b2),
                         ("B3 strict (B1 and B2)", b3)):
            print("   " + rate(msk, lbl, gate=gateA))

    print()
    print("   PER-BLOCK (amendment 1: reported beside the pooled estimate so seed")
    print("   disagreement is visible rather than averaged away)")
    print(f"   {'seed block':42s} {'n':>4s} {'B1':>6s} {'B2':>6s} {'B3':>6s} {'intact':>7s}")
    for b in blocks:
        m = b["m"]
        q1 = m["AA"] < m["AB"]
        q2 = m["AA"] <= B2_THRESHOLD
        print(f"   {b['arm'][-24:]:42s} {m['n']:4d} {int(q1.sum()):6d} {int(q2.sum()):6d} "
              f"{int((q1 & q2).sum()):6d} "
              + ("      -" if b["gA"] is None else f"{int(b['gA'].sum()):7d}"))

    print()
    print("=" * 94)
    print("2. POSITIVE CONTROL -- 7DYN against its own crystal, same frame, same N")
    print("   " + rate(BB <= B2_THRESHOLD, "B2-equivalent on B"))
    if gateB is not None:
        print("   " + rate(BB <= B2_THRESHOLD, "B2-equivalent on B, gated", gate=gateB))
    print(f"   mean B->B {BB.mean():.3f}   mean B->A {BA.mean():.3f}   "
          f"mean A->A {AA.mean():.3f}   mean A->B {AB.mean():.3f}")
    print("   prereg: if the control's rate is not high, the frame or the dump is")
    print("   wrong and the A numbers are not interpretable.")

    print()
    print("=" * 94)
    print(f"3. BEST-OF-N  E[min rmsd to A], N draws WITHOUT replacement, {BOOTS} resamples, "
          f"{PCT[0]}-{PCT[1]} band")
    curve = best_of_n_fast(AA, seed=20261216)
    ctrl = best_of_n_fast(BB, seed=20261216)
    print(f"   {'N':>4s} {'E[min->A]':>10s} {'[p5':>8s} {'p95]':>8s}   "
          f"{'E[min->B] (control)':>19s}")
    marks = [n for n in (1, 2, 5, 10, 20, 50, 100, 150, 200) if n <= N]
    for n in marks:
        cN, cM, cL, cH = curve[n - 1]
        kN, kM, kL, kH = ctrl[n - 1]
        print(f"   {cN:4d} {cM:10.3f} {cL:8.3f} {cH:8.3f}   {kM:19.3f}")
    print(f"   absolute best of {N} against A: {AA.min():.3f} A "
          f"(against B: {BB.min():.3f} A)")
    if gateA is not None and gateA.any():
        print(f"   absolute best of the {int(gateA.sum())} CHEMICALLY INTACT samples: "
              f"{AA[gateA].min():.3f} A")

    print()
    print("Superposition is on the groove CA only; the peptide is never fitted to itself.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
