#!/usr/bin/env python3
"""PREREG_near7cir_clustering.md. CPU only -- the 200 samples are already on disk.

Reuses score_state_contrast.Rec/groove_map/peptide_map/kabsch directly, the same
functions cross_error_matrix.matrix calls, so the frame is provably the one the
basin scorer uses, not a reimplementation of it.
"""
import sys
import argparse

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import numpy as np                                    # noqa: E402
import score_state_contrast as S                       # noqa: E402
from cross_error_matrix import matrix as cross_matrix  # noqa: E402
from basin_at_n200 import chem_ok                       # noqa: E402

B2_THRESHOLD = 1.10
NEAR_THRESHOLD = 1.50


def block_data(arm_dir, a, b):
    """One seed block: per-sample AA/AB (via the audited matrix()) AND the raw
    peptide coordinates already co-registered into the common frame, so a second
    independent extraction confirms the first rather than silently replacing it."""
    ra, rb = S.Rec(a, arm_dir), S.Rec(b, arm_dir)
    for r in (ra, rb):
        ok, msg = r.order_ok()
        if not ok:
            raise RuntimeError(f"{r.pid}: atom order unverified ({msg})")

    ga, gb = ra.groove_map(), rb.groove_map()
    sg = sorted(set(ga) & set(gb))
    GA = np.array([ga[k] for k in sg])
    ref = ra.true[GA]

    pa = S.peptide_map(ra)
    sp = sorted(pa.keys())
    PA = np.array([pa[k] for k in sp])

    n = len(ra.pred)
    Pa = np.stack([S.kabsch(ra.pred[k][GA], ref)(ra.pred[k][PA]) for k in range(n)])
    xa = ra.true[PA]

    m = cross_matrix(arm_dir, a, b)
    assert m["n_pos"] == len(sp), (m["n_pos"], len(sp))
    # independent cross-check: my own AA recomputation must match matrix()'s to float tol
    my_AA = np.array([float(S.rmsd(Pa[k], xa)) for k in range(n)])
    assert np.allclose(my_AA, m["AA"], atol=1e-6), \
        f"my recomputed AA disagrees with cross_error_matrix.matrix: max diff {np.abs(my_AA - m['AA']).max()}"

    return dict(Pa=Pa, AA=m["AA"], AB=m["AB"], n=n, n_pos=len(sp))


def pairwise_rmsd_matrix(Pa):
    n = Pa.shape[0]
    D = np.zeros((n, n))
    for i in range(n):
        diff = Pa[i][None, :, :] - Pa  # (n, n_pos, 3)
        D[i] = np.sqrt((diff ** 2).sum(axis=2).mean(axis=1))
    return D


def within_group_mean(D, idx):
    k = len(idx)
    if k < 2:
        return float("nan")
    sub = D[np.ix_(idx, idx)]
    iu = np.triu_indices(k, k=1)
    return float(sub[iu].mean())


def null_distribution(D, k, n_total, draws=1000, seed=0):
    rng = np.random.default_rng(seed)
    out = np.empty(draws)
    for d in range(draws):
        idx = rng.choice(n_total, size=k, replace=False)
        out[d] = within_group_mean(D, idx)
    return out


def verdict(observed, null):
    p5, p50 = np.percentile(null, 5), np.percentile(null, 50)
    pctile = float((null <= observed).mean() * 100)
    if observed <= p5:
        v = "GENUINE MODE (<= 5th pct of null)"
    elif observed >= p50:
        v = "SCATTER (>= 50th pct of null)"
    else:
        v = "AMBIGUOUS (between 5th and 50th pct)"
    return v, pctile, p5, p50


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--arms", required=True)
    ap.add_argument("--a", default="7cir")
    ap.add_argument("--b", default="7dyn")
    args = ap.parse_args()
    arms = [s.strip() for s in args.arms.split(",") if s.strip()]

    blocks = []
    for arm in arms:
        arm_dir = args.root.rstrip("/") + "/" + arm
        bd = block_data(arm_dir, args.a, args.b)
        gA = chem_ok(args.a, arm_dir, bd["n"])
        blocks.append((arm, bd, gA))
        print(f"  {arm}: n={bd['n']}, n_pos={bd['n_pos']}, intact {int(gA.sum())}/{bd['n']}")

    Pa = np.concatenate([bd["Pa"] for _, bd, _ in blocks], axis=0)
    AA = np.concatenate([bd["AA"] for _, bd, _ in blocks])
    AB = np.concatenate([bd["AB"] for _, bd, _ in blocks])
    gA = np.concatenate([g for _, _, g in blocks])
    block_names = np.concatenate([[name] * bd["n"] for name, bd, _ in blocks])
    block_idx = np.concatenate([np.arange(bd["n"]) for _, bd, _ in blocks])
    N = len(AA)
    print(f"\nN = {N} total, n_pos = {blocks[0][1]['n_pos']} peptide CA per sample\n")

    near9 = np.flatnonzero(AA < NEAR_THRESHOLD)
    b1_31 = np.flatnonzero(AA < AB)
    intact = np.flatnonzero(gA)
    broken = np.flatnonzero(~gA)

    print("SANITY CHECK against the already-published counts (must match before anything else):")
    print(f"  AA < {NEAR_THRESHOLD}: {len(near9)} (report says 9)")
    print(f"  B1 (AA < AB):         {len(b1_31)} (report says 31)")
    print(f"  intact (B0):          {len(intact)} (report says 51)")
    print(f"  best AA:              {AA.min():.4f} (report says 0.824)")
    best_i = int(np.argmin(AA))
    print(f"  best sample:          block={block_names[best_i]} idx={block_idx[best_i]}")

    print("\nComputing the full 200x200 pairwise peptide-CA RMSD matrix...")
    D = pairwise_rmsd_matrix(Pa)
    iu_all = np.triu_indices(N, k=1)
    print(f"  ensemble-wide mean pairwise RMSD (all {len(iu_all[0])} pairs): {D[iu_all].mean():.3f} A")

    print("\n" + "=" * 90)
    print("CLUSTERING TEST (pre-registered: PREREG_near7cir_clustering.md)")
    for label, idx in (("G_near9 (AA<1.50)", near9), ("G_b1 (31, AA<AB)", b1_31),
                        ("G_intact (51, B0 pass)", intact), ("G_broken (149, B0 fail)", broken)):
        obs = within_group_mean(D, idx)
        null = null_distribution(D, len(idx), N, draws=1000, seed=0)
        v, pctile, p5, p50 = verdict(obs, null)
        print(f"\n  {label}: k={len(idx)}")
        print(f"    observed within-group mean pairwise RMSD : {obs:.3f} A")
        print(f"    null (1000 random size-{len(idx)} subsets): mean {null.mean():.3f}  "
              f"p5 {p5:.3f}  p50 {p50:.3f}  p95 {np.percentile(null, 95):.3f}")
        print(f"    observed sits at the {pctile:.1f} percentile of the null")
        print(f"    VERDICT: {v}")

    print("\n" + "=" * 90)
    print(f"STANDING FLAG -- best sample (AA={AA.min():.3f}): block={block_names[best_i]} "
          f"idx={block_idx[best_i]}. Its covalent-bond and non-bonded contact geometry is "
          "checked separately by scripts/analysis/check_best_sample_contacts.py and must "
          "accompany ANY future citation of this sample.")


if __name__ == "__main__":
    main()
