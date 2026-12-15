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


def stats(Dp: np.ndarray, Dt: np.ndarray) -> dict:
    """Dp, Dt flattened (n_atoms*3,)."""
    tt = float(Dt @ Dt)
    pp = float(Dp @ Dp)
    pt = float(Dp @ Dt)
    e_raw = float((Dp - Dt) @ (Dp - Dt)) / tt
    cos = pt / np.sqrt(pp * tt) if pp > 0 and tt > 0 else 0.0
    return dict(e_raw=e_raw, cos=cos, e_scaled=1.0 - cos ** 2,
                alpha=(pt / pp) if pp > 0 else np.nan,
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
    a = ap.parse_args()

    truth_arm = a.truth_arm or a.arm
    rng = np.random.default_rng(a.seed)
    print(f"\n arm={a.arm}  truth={truth_arm}  "
          f"{'MEAN predictions (unpaired)' if a.unpaired else 'per-sample paired'}")
    print(f" {'pair':<12} {'n':>4} {'|Dt| A':>8} {'E_raw':>18} {'E_scaled':>18} "
          f"{'cos':>7} {'alpha':>7}")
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

        if a.unpaired:
            Dp = (PBs.mean(0) - PAs.mean(0)).reshape(-1)
            s = stats(Dp, Dt)
            print(f" {spec:<12} {n:>4} {np.linalg.norm(Dt):>8.3f} "
                  f"{s['e_raw']:>18.3f} {s['e_scaled']:>18.3f} "
                  f"{s['cos']:>7.3f} {s['alpha']:>7.3f}")
            continue

        per = [stats((PBs[k] - PAs[k]).reshape(-1), Dt) for k in range(n)]
        def ci(key):
            v = np.array([p[key] for p in per])
            draws = [v[rng.integers(0, n, n)].mean() for _ in range(a.boot)]
            return v.mean(), *np.percentile(draws, [2.5, 97.5])
        er, erl, erh = ci("e_raw")
        es, esl, esh = ci("e_scaled")
        cs = np.mean([p["cos"] for p in per])
        al = np.mean([p["alpha"] for p in per])
        print(f" {spec:<12} {n:>4} {np.linalg.norm(Dt):>8.3f} "
              f"{er:>7.3f} [{erl:>5.3f},{erh:>5.3f}] "
              f"{es:>7.3f} [{esl:>5.3f},{esh:>5.3f}] {cs:>7.3f} {al:>7.3f}")

    print("\n E_raw = 1.0 is exactly as good as predicting NO change between the states."
          "\n E_scaled is the error left after rescaling the predicted differential by the"
          "\n best possible scalar: it is the floor a perfect gain control could reach, so"
          "\n E_scaled near 0 means amplitude was the whole problem and E_scaled near 1"
          "\n means the direction is wrong and no amount of rescaling will help.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
