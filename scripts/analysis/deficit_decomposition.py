#!/usr/bin/env python3
"""Is the differential deficit small individual motion, or cancellation on averaging?

THE QUESTION. The ensemble-mean differential is about three times too small, but the
per-sample least-squares gain alpha* is near 1. Those two facts are consistent with two very
different models of the failure, and they call for opposite interventions:

  MAGNITUDE   each sample moves too little, and averaging is incidental.
              -> the fix is gain: make the model move further.
  CANCELLATION each sample moves about the right distance but in a different direction,
              so the mean shrinks.
              -> gain cannot help (it scales signal and scatter alike, which is exactly
                 what the fixed-3x test found); the fix is coherence.

THE DECOMPOSITION. Write the per-sample differential D_k = Dbar + e_k, with Dbar the mean
and e_k the residual, which has mean zero by construction. Then, exactly,

    mean_k |D_k|^2  =  |Dbar|^2  +  mean_k |e_k|^2
       typical          coherent      incoherent

so the per-sample motion splits into a part that survives averaging and a part that cancels.
Three ratios follow, and together they say which story is true:

    mag   = sqrt(mean|D_k|^2) / |Dt|     does a TYPICAL SAMPLE move far enough?
    coh   = |Dbar| / sqrt(mean|D_k|^2)   how much of that motion survives averaging?
    mean_ratio = |Dbar| / |Dt| = mag * coh

A pure magnitude deficit has mag << 1 and coh ~ 1. Pure cancellation has mag ~ 1 and
coh << 1. The product is the familiar ~1/3.

THE NULL FOR coh. Independent isotropic directions in high dimension give
coh ~ 1/sqrt(n), which at n = 50 is 0.141. A coh ABOVE that is partial coherence, not
cancellation; a coh AT it means the differential is indistinguishable from independent
noise with no common component at all. The null is printed alongside so coh is never read
without it.

TWO SCALINGS THAT ARE NOT THE SAME NUMBER, AND MUST NOT BE AVERAGED TOGETHER.
    alpha_mean   = <Dbar, Dt> / |Dbar|^2          the gain that best fixes the MEAN
    mean alpha_k = mean_k <D_k,Dt>/|D_k|^2        the average of per-sample gains
The first is what a method applied to an ensemble prediction would need; the second is a
summary of individual samples. alpha* is a ratio with |D|^2 in the denominator, so it does
NOT commute with averaging and the two differ systematically -- conflating them is what made
a "3.2-3.4x under-production" out of a per-sample gain near 1. Both are reported, labelled.
(Signed projection, by contrast, IS linear in the prediction and does commute: mean_k of
<delta_k,u>/|u|^2 equals the projection of the mean. Recovery numbers are unaffected by
this distinction.)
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


def differentials(root, arm, truth_arm, x, y):
    ra, PA, TA, TB, sp, GA, ref = frame_and_truth(root, truth_arm, x, y)
    rb = S.Rec(y, os.path.join(root, arm))
    ra2 = S.Rec(x, os.path.join(root, arm))
    Dt = (TB - TA).reshape(-1)
    pa_map, pb_map = S.peptide_map(ra2), S.peptide_map(rb)
    IA = np.array([pa_map[k] for k in sp])
    IB = np.array([pb_map[k] for k in sp])
    ga2, gb2 = ra2.groove_map(), rb.groove_map()
    sg2 = sorted(set(ga2) & set(gb2))
    GA2 = np.array([ga2[k] for k in sg2])
    GB2 = np.array([gb2[k] for k in sg2])
    PAs = np.stack([S.kabsch(p[GA2], ref)(p[IA]) for p in ra2.pred])
    PBs = np.stack([S.kabsch(p[GB2], ref)(p[IB]) for p in rb.pred])
    if len(PAs) != len(PBs):
        raise RuntimeError(f"sample counts differ: {len(PAs)} vs {len(PBs)}")
    D = (PBs - PAs).reshape(len(PAs), -1)
    return D, Dt, len(sp)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--arms", required=True, help="comma-separated")
    ap.add_argument("--pairs", required=True, help="comma-separated a:b")
    ap.add_argument("--alpha", type=float, default=3.0)
    ap.add_argument("--boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    print(f"\n{'arm':<22} {'pair':<12} {'n':>3} {'mag':>6} {'coh':>6} {'null':>6} "
          f"{'mean/|Dt|':>9} {'a_mean':>7} {'mean a_k':>8}")
    rows = []
    for arm in [s.strip() for s in a.arms.split(",")]:
        for spec in [s.strip() for s in a.pairs.split(",")]:
            x, y = spec.split(":")
            try:
                D, Dt, natoms = differentials(a.root, arm, arm, x, y)
            except Exception as e:
                print(f"{arm:<22} {spec:<12}  !! {str(e)[:60]}")
                continue
            n = len(D)
            Dbar = D.mean(0)
            typ = np.sqrt((D ** 2).sum(1).mean())
            tt = np.sqrt(Dt @ Dt)
            mag = typ / tt
            coh = np.linalg.norm(Dbar) / typ
            null = 1.0 / np.sqrt(n)
            a_mean = (Dbar @ Dt) / (Dbar @ Dbar)
            a_k = np.mean([(d @ Dt) / (d @ d) for d in D])
            print(f"{arm:<22} {spec:<12} {n:>3} {mag:>6.3f} {coh:>6.3f} {null:>6.3f} "
                  f"{np.linalg.norm(Dbar)/tt:>9.3f} {a_mean:>7.3f} {a_k:>8.3f}")
            rows.append((arm, spec, D, Dt, natoms))

    # ---- fixed gain on the ENSEMBLE MEAN, with a paired bootstrap -----------------------
    print(f"\n fixed gain alpha={a.alpha} applied to the ENSEMBLE MEAN differential")
    print(f" {'arm':<22} {'pair':<12} {'rms a=1':>8} {f'rms a={a.alpha:g}':>9} "
          f"{'diff':>8} {'95% CI':>18}  verdict")
    for arm, spec, D, Dt, natoms in rows:
        n = len(D)
        def rms_at(idx, al):
            Db = D[idx].mean(0)
            v = al * Db - Dt
            return float(np.sqrt((v @ v) / natoms))
        base = np.arange(n)
        r1, r3 = rms_at(base, 1.0), rms_at(base, a.alpha)
        draws = []
        for _ in range(a.boot):
            idx = rng.integers(0, n, n)
            draws.append(rms_at(idx, a.alpha) - rms_at(idx, 1.0))
        lo, hi = np.percentile(draws, [2.5, 97.5])
        verdict = ("BETTER" if hi < 0 else "worse" if lo > 0 else "n.r.")
        print(f" {arm:<22} {spec:<12} {r1:>8.3f} {r3:>9.3f} {r3-r1:>+8.3f} "
              f"[{lo:>+7.3f},{hi:>+7.3f}]  {verdict}")

    # ---- pooled optimal scaling --------------------------------------------------------
    if rows:
        num = sum(float(D.mean(0) @ Dt) for _, _, D, Dt, _ in rows)
        den = sum(float(D.mean(0) @ D.mean(0)) for _, _, D, Dt, _ in rows)
        pooled = num / den if den > 0 else np.nan
        per = [float((D.mean(0) @ Dt) / (D.mean(0) @ D.mean(0))) for _, _, D, Dt, _ in rows]
        print(f"\n POOLED optimal gain over all {len(rows)} arm-pairs (ONE alpha for all, "
              f"still fitted to the crystals -> ORACLE): {pooled:.3f}")
        print(f" mean of the PER-PAIR optimal gains (a different quantity): "
              f"{np.mean(per):.3f}   range {min(per):.3f} to {max(per):.3f}")
        print(" These are not interchangeable: the pooled value weights pairs by |Dbar|^2,"
              "\n the mean weights them equally, and neither is the mean of per-SAMPLE gains.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
