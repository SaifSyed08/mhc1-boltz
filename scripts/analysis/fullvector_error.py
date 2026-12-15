#!/usr/bin/env python3
"""Full-vector error against the zero-motion null, and a direct test of amplitude-only.

THE NULL THAT MATTERS. Every differential statistic this project has used -- recovery,
displacement error, coupling -- asks whether the model moved the peptide the right way. None
of them asks the harder question: is the model's predicted differential BETTER THAN
PREDICTING NO DIFFERENTIAL AT ALL? That null is free, needs no sampling, and is the one a
reviewer reaches for first. So:

    D_t = truth_B  - truth_A            the differential the crystals show
    D_p = pred_B   - pred_A             the differential the model produces

    E_raw = |D_p - D_t|^2 / |D_t|^2

E_raw = 1.0 is exactly as good as predicting zero motion. BELOW 1 the model's differential
helps; ABOVE 1 the model would have done better saying nothing changed. A model can have a
positive recovery and still score above 1, because recovery only looks at the component
along D_t and ignores everything the model adds off-axis.

THE AMPLITUDE-ONLY TEST. The trunk-patching work concluded that the phospho signal supplies
amplitude and sign along a direction the model already has, rather than the direction itself.
That claim makes a sharp, falsifiable prediction about this decomposition. Writing
cos = <D_p,D_t>/(|D_p||D_t|), the error after rescaling D_p by the BEST possible scalar is

    alpha*  = <D_p,D_t> / |D_p|^2
    E_scaled = min_alpha |alpha*D_p - D_t|^2 / |D_t|^2 = 1 - cos^2

E_scaled is the floor reachable by fixing amplitude alone and changing nothing else.

    If amplitude is the whole problem,  E_scaled << E_raw  and  E_scaled -> 0.
    If direction is the problem,        E_scaled stays near 1 however E_raw behaves.

The gap between E_raw and E_scaled is exactly how much of the error a perfect gain control
would remove. Reporting both turns "amplitude, not direction" from an interpretation into a
number.

PAIRING. Samples are paired by index across the two records, which is only meaningful for
arms run with BOLTZ_KEYED_NOISE, where sample k of each record shares its noise draw. For
unkeyed arms pass --unpaired, which compares the per-record MEAN predictions instead and
reports no per-sample interval; pairing unkeyed draws by index would invent a correspondence
that does not exist.
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_state_contrast as S  # noqa: E402
from patch_recovery import frame_and_truth  # noqa: E402


def stats(Dp: np.ndarray, Dt: np.ndarray, n_atoms: int, alpha_fixed: float) -> dict:
    """Dp, Dt flattened (n_atoms*3,).

    THREE REGIMES, AND THEY MUST NOT BE MIXED.

      alpha = 1          what the model actually produces.          DEPLOYABLE
      alpha = alpha_fixed  one constant applied to every pair,
                         chosen in advance, never fitted here.      DEPLOYABLE
      alpha = alpha*     the per-pair least-squares optimum, which
                         is computed FROM the crystal being scored.  ORACLE

    alpha* is an upper bound on what any gain control could achieve, not a result anyone
    could obtain without already knowing the answer. It is reported because the gap between
    it and the fixed gain is the cost of not knowing, and it is labelled ORACLE everywhere
    so it cannot be quoted as a method.
    """
    tt = float(Dt @ Dt)
    pp = float(Dp @ Dp)
    pt = float(Dp @ Dt)
    cos = pt / np.sqrt(pp * tt) if pp > 0 and tt > 0 else 0.0
    alpha_star = (pt / pp) if pp > 0 else np.nan

    def rms(v):
        return float(np.sqrt((v @ v) / n_atoms))

    return dict(
        e_raw=float((Dp - Dt) @ (Dp - Dt)) / tt,
        e_fixed=float((alpha_fixed * Dp - Dt) @ (alpha_fixed * Dp - Dt)) / tt,
        e_scaled=1.0 - cos ** 2,
        rms_zero=rms(Dt),
        rms_raw=rms(Dp - Dt),
        rms_fixed=rms(alpha_fixed * Dp - Dt),
        rms_oracle=rms(alpha_star * Dp - Dt) if np.isfinite(alpha_star) else np.nan,
        cos=cos, alpha=alpha_star,
        norm_ratio=np.sqrt(pp / tt) if tt > 0 else np.nan)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--arm", required=True)
    ap.add_argument("--truth-arm", default=None, help="defaults to --arm")
    ap.add_argument("--pairs", required=True,
                    help="comma-separated a:b, e.g. 7cir:7dyn,7ciq:7dyn")
    ap.add_argument("--boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--unpaired", action="store_true")
    ap.add_argument("--alpha", type=float, default=3.0,
                    help="ONE fixed gain applied to every pair alike, never fitted to the "
                         "crystal being scored. Deployable, unlike the per-pair optimum.")
    a = ap.parse_args()

    truth_arm = a.truth_arm or a.arm
    rng = np.random.default_rng(a.seed)
    print(f"\n arm={a.arm}  truth={truth_arm}  "
          f"{'MEAN predictions (unpaired)' if a.unpaired else 'per-sample paired'}")
    print(f" fixed gain alpha={a.alpha}  (RMS in A per atom; 'zero' = predict no change)")
    print(f" {'pair':<12} {'n':>4} {'rms_zero':>9} {'rms a=1':>9} "
          f"{f'rms a={a.alpha:g}':>9} {'| rms ORACLE':>13} {'cos':>7} {'a*':>7}")
    for spec in a.pairs.split(","):
        x, y = spec.strip().split(":")
        try:
            ra, PA, TA, TB, sp, GA, ref = frame_and_truth(a.root, truth_arm, x, y)
            rb = S.Rec(y, os.path.join(a.root, a.arm))
            ra2 = S.Rec(x, os.path.join(a.root, a.arm))
        except Exception as e:
            print(f" {spec:<12}  !! {e}")
            continue
        Dt = (TB - TA).reshape(-1)

        pa_map, pb_map = S.peptide_map(ra2), S.peptide_map(rb)
        try:
            IA = np.array([pa_map[k] for k in sp])
            IB = np.array([pb_map[k] for k in sp])
        except KeyError as e:
            print(f" {spec:<12}  !! peptide position {e} missing in {a.arm}")
            continue
        ga2, gb2 = ra2.groove_map(), rb.groove_map()
        sg2 = sorted(set(ga2) & set(gb2))
        GA2 = np.array([ga2[k] for k in sg2])
        GB2 = np.array([gb2[k] for k in sg2])

        PAs = np.stack([S.kabsch(p[GA2], ref)(p[IA]) for p in ra2.pred])
        PBs = np.stack([S.kabsch(p[GB2], ref)(p[IB]) for p in rb.pred])
        n = min(len(PAs), len(PBs))
        if n == 0:
            print(f" {spec:<12}  !! no samples")
            continue
        if len(PAs) != len(PBs):
            print(f" {spec:<12}  !! sample counts differ: {len(PAs)} vs {len(PBs)};"
                  f" refusing to truncate silently")
            continue

        na = len(sp)
        if a.unpaired:
            Dp = (PBs.mean(0) - PAs.mean(0)).reshape(-1)
            s = stats(Dp, Dt, na, a.alpha)
            print(f" {spec:<12} {n:>4} {s['rms_zero']:>9.3f} {s['rms_raw']:>9.3f} "
                  f"{s['rms_fixed']:>9.3f} | {s['rms_oracle']:>11.3f} "
                  f"{s['cos']:>7.3f} {s['alpha']:>7.3f}")
            continue

        per = [stats((PBs[k] - PAs[k]).reshape(-1), Dt, na, a.alpha) for k in range(n)]
        def ci(key):
            v = np.array([p[key] for p in per])
            draws = [v[rng.integers(0, n, n)].mean() for _ in range(a.boot)]
            return v.mean(), *np.percentile(draws, [2.5, 97.5])
        rz = per[0]["rms_zero"]
        rr, rrl, rrh = ci("rms_raw")
        rf, rfl, rfh = ci("rms_fixed")
        ro, _, _ = ci("rms_oracle")
        cs = np.mean([p["cos"] for p in per])
        al = np.mean([p["alpha"] for p in per])
        better = "BETTER" if rfh < rr else ("worse" if rfl > rr else "n.r.")
        print(f" {spec:<12} {n:>4} {rz:>9.3f} {rr:>9.3f} "
              f"{rf:>9.3f} | {ro:>11.3f} {cs:>7.3f} {al:>7.3f}   "
              f"a={a.alpha:g} vs a=1: {better}  "
              f"[{rfl:.3f},{rfh:.3f}] vs [{rrl:.3f},{rrh:.3f}]")

    print("\n DEPLOYABLE columns: rms a=1 and rms a=%g. ORACLE column: rms at the per-pair"
          "\n least-squares optimum a*, computed from the crystal being scored -- an upper"
          "\n bound on any gain control, not a method. rms_zero is the error of predicting"
          "\n no change at all; a column above it is worse than saying nothing happened."
          % a.alpha)
    print("\n E_raw = 1.0 is exactly as good as predicting NO change between the states."
          "\n E_scaled is the error left after rescaling the predicted differential by the"
          "\n best possible scalar: it is the floor a perfect gain control could reach, so"
          "\n E_scaled near 0 means amplitude was the whole problem and E_scaled near 1"
          "\n means the direction is wrong and no amount of rescaling will help.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
