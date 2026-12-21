#!/usr/bin/env python3
"""Adversarial re-examination of RESULT_near7cir_clustering.md, per Saif's six-point
attack, 2026-12-21. Reuses the exact same frame extraction as cluster_near7cir.py
(not reimplemented from scratch) so any disagreement is a real finding, not drift.
"""
import sys
import argparse

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import numpy as np                                     # noqa: E402
import score_state_contrast as S                        # noqa: E402
from cross_error_matrix import matrix as cross_matrix    # noqa: E402
from basin_at_n200 import chem_ok                         # noqa: E402
from cluster_near7cir import block_data, pairwise_rmsd_matrix, within_group_mean  # noqa: E402

NEAR = 1.50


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

    Pa = np.concatenate([bd["Pa"] for _, bd, _ in blocks], axis=0)
    AA = np.concatenate([bd["AA"] for _, bd, _ in blocks])
    AB = np.concatenate([bd["AB"] for _, bd, _ in blocks])
    gA = np.concatenate([g for _, _, g in blocks])
    block_names = np.concatenate([[name] * bd["n"] for name, bd, _ in blocks])
    N = len(AA)
    near9 = np.flatnonzero(AA < NEAR)
    print(f"N={N}, near9 (AA<{NEAR}) = {len(near9)}: indices {near9.tolist()}, AA values "
          f"{np.round(AA[near9], 3).tolist()}")

    D = pairwise_rmsd_matrix(Pa)
    observed = within_group_mean(D, near9)
    print(f"observed within-group mean pairwise RMSD (near9): {observed:.4f} A\n")

    print("=" * 94)
    print("CHECK 1: distance-matched null -- nearest-9-neighbours of EVERY one of the 200")
    print("samples used as an alternative 'center', instead of 7CIR's crystal. If 7CIR's")
    print("near-9 is unremarkable among these, the tightness is generic nearest-neighbour")
    print("geometry, not a 7CIR-specific feature.")
    null1 = np.empty(N)
    for s in range(N):
        d = D[s].copy()
        d[s] = np.inf
        nearest9_of_s = np.argsort(d)[:9]
        null1[s] = within_group_mean(D, nearest9_of_s)
    pct1 = float((null1 <= observed).mean() * 100)
    print(f"  null (200 other-center nearest-9 sets): mean {null1.mean():.3f}  "
          f"p5 {np.percentile(null1,5):.3f}  p50 {np.percentile(null1,50):.3f}  "
          f"p95 {np.percentile(null1,95):.3f}")
    print(f"  observed {observed:.3f} sits at the {pct1:.1f} percentile of THIS null")
    check1_pass = observed <= np.percentile(null1, 5)
    print(f"  CHECK 1: {'SURVIVES' if check1_pass else 'FAILS'} "
          f"(needs <= 5th percentile to survive)")

    print("\n" + "=" * 94)
    print("CHECK 2: validity composition of the null")
    n_intact_in_near9 = int(gA[near9].sum())
    print(f"  of the 9 near-7CIR samples, {n_intact_in_near9} are chemically intact (B0 pass)")
    intact_idx = np.flatnonzero(gA)
    rng = np.random.default_rng(1)
    null2 = np.empty(1000)
    for d_ in range(1000):
        idx = rng.choice(intact_idx, size=len(near9), replace=False)
        null2[d_] = within_group_mean(D, idx)
    pct2 = float((null2 <= observed).mean() * 100)
    print(f"  null restricted to the 51 intact samples only (1000 draws): mean {null2.mean():.3f}  "
          f"p5 {np.percentile(null2,5):.3f}  p50 {np.percentile(null2,50):.3f}")
    print(f"  observed {observed:.3f} sits at the {pct2:.1f} percentile of THIS null")
    check2_pass = observed <= np.percentile(null2, 5)
    print(f"  CHECK 2: {'SURVIVES' if check2_pass else 'FAILS'} "
          f"(needs <= 5th percentile to survive)")

    print("\n" + "=" * 94)
    print("CHECK 3: does the mode survive the non-bonded gate?")
    import sys as _sys
    _sys.path.insert(0, "boltz-src/src")
    from boltz.data.types import Structure as _Structure

    def _decode(a):
        return "".join(chr(c + 32) for c in a if c != 0)

    st7 = _Structure.load("data/processed/structures/7cir.npz")
    names7 = [_decode(a["name"]) for a in st7.atoms]
    SEP_O1P, ARG5_NH2 = 3127, 3140   # verified earlier tonight against this exact npz
    assert names7[SEP_O1P] == "O1P" and names7[ARG5_NH2] == "NH2"
    pep_lo, pep_hi, heavy_hi = 3087, 3184, 2251

    check3_detail = []
    n_sep_clash, n_any_clash = 0, 0
    for k in near9:
        bn = str(block_names[k])
        cum = 0
        local_idx = None
        for name, bd, _ in blocks:
            if name == bn:
                local_idx = k - cum
                break
            cum += bd["n"]
        z = np.load(f"{args.root.rstrip('/')}/{bn}/structures/7cir/coords.npz")
        P = z["pred"].astype(np.float64)[local_idx]
        sep_d = float(np.linalg.norm(P[SEP_O1P] - P[ARG5_NH2]))
        # worst (closest) non-bonded contact anywhere between peptide and heavy chain,
        # excluding adjacent-residue backbone pairs (not meaningful here, heavy vs pep only)
        worst = np.inf
        for pi in range(pep_lo, pep_hi):
            d = np.linalg.norm(P[:heavy_hi] - P[pi], axis=1)
            m = float(d.min())
            if m < worst:
                worst = m
        is_sep_clash = sep_d < 2.5
        n_sep_clash += int(is_sep_clash)
        n_any_clash += int(worst < 2.0)
        check3_detail.append((int(k), bn[-24:], int(local_idx), round(sep_d, 3), round(worst, 3)))
        print(f"  idx={k:3d} block={bn[-24:]:26s} local={local_idx:2d}  "
              f"SEP4(O1P)-Arg5(NH2)={sep_d:6.3f} A{' <-- CLASH' if is_sep_clash else ''}  "
              f"worst pep-heavy contact={worst:6.3f} A{' <-- CLASH' if worst < 2.0 else ''}")
    print(f"\n  of 9: {n_sep_clash} carry the SEP4-Arg5 clash specifically; "
          f"{n_any_clash} carry ANY heavy-chain non-bonded clash under 2.0 A")
    check3_pass = n_sep_clash < 5   # majority
    print(f"  CHECK 3: {'SURVIVES' if check3_pass else 'FAILS (majority share the fabricated salt bridge)'}")

    print("\n" + "=" * 94)
    print("CHECK 4: threshold sweep")
    for thr in (1.25, 1.50, 1.75, 2.00, 2.25):
        idxk = np.flatnonzero(AA < thr)
        k = len(idxk)
        if k < 2:
            print(f"  thr={thr:.2f}  n={k}  (too few to test)")
            continue
        obs_k = within_group_mean(D, idxk)
        null_k = np.empty(1000)
        rng2 = np.random.default_rng(2)
        for d_ in range(1000):
            idx = rng2.choice(N, size=k, replace=False)
            null_k[d_] = within_group_mean(D, idx)
        pct_k = float((null_k <= obs_k).mean() * 100)
        print(f"  thr={thr:.2f}  n={k:3d}  observed={obs_k:.3f}  null_p50={np.percentile(null_k,50):.3f}  "
              f"percentile={pct_k:5.1f}  {'SURVIVES(<=5)' if pct_k<=5 else ('BORDERLINE' if pct_k<50 else 'FAILS')}")

    print("\n" + "=" * 94)
    print("CHECK 5: is the near9 centroid actually near 7CIR specifically?")
    centroid = Pa[near9].mean(axis=0)
    # xa (7cir truth) already in frame; get xb (7dyn truth) via cross_matrix per block (same every block)
    m0 = cross_matrix(args.root.rstrip("/") + "/" + arms[0], args.a, args.b)
    xa_full = blocks[0][1]  # not directly xa; recompute properly below
    # Recompute xa, xb, and xc(7ciq) directly, independent of per-block storage
    ra = S.Rec(args.a, args.root.rstrip("/") + "/" + arms[0])
    rb = S.Rec(args.b, args.root.rstrip("/") + "/" + arms[0])
    ga, gb = ra.groove_map(), rb.groove_map()
    sg = sorted(set(ga) & set(gb))
    GA = np.array([ga[kk] for kk in sg])
    ref = ra.true[GA]
    pa_map, pb_map = S.peptide_map(ra), S.peptide_map(rb)
    sp = sorted(set(pa_map.keys()) & set(pb_map.keys()))
    PA = np.array([pa_map[kk] for kk in sp])
    PB = np.array([pb_map[kk] for kk in sp])
    xa = ra.true[PA]
    GB = np.array([gb[kk] for kk in sg])
    TB = S.kabsch(rb.true[GB], ref)
    xb = TB(rb.true[PB])
    try:
        rc = S.Rec("7ciq", args.root.rstrip("/") + "/" + arms[0])
        gc = rc.groove_map()
        sgc = sorted(set(sg) & set(gc.keys()))
        pc_map = S.peptide_map(rc)
        spc = sorted(set(sp) & set(pc_map.keys()))
        if len(sgc) >= 60 and len(spc) >= 5:
            GAc = np.array([ga[kk] for kk in sgc])
            GC = np.array([gc[kk] for kk in sgc])
            refc = ra.true[GAc]
            TC = S.kabsch(rc.true[GC], refc)
            PC = np.array([pc_map[kk] for kk in spc])
            xc_partial = TC(rc.true[PC])
            # express on the shared spc positions of centroid/xa/xb too
            pos_to_col = {p: i for i, p in enumerate(sp)}
            cols = [pos_to_col[p] for p in spc]
            cen_sub, xa_sub, xb_sub = centroid[cols], xa[cols], xb[cols]
            print(f"  7CIQ comparison restricted to {len(spc)} shared peptide positions")
            print(f"  centroid vs 7CIQ: {S.rmsd(cen_sub, xc_partial):.3f} A  "
                  f"(xa-vs-xc for reference: {S.rmsd(xa_sub, xc_partial):.3f} A)")
        else:
            print(f"  7CIQ: insufficient shared atoms (groove {len(sgc)}, peptide {len(spc)}); skipped")
    except Exception as exc:
        print(f"  7CIQ comparison failed: {type(exc).__name__}: {exc}")

    print(f"  centroid vs 7CIR (A): {S.rmsd(centroid, xa):.3f} A")
    print(f"  centroid vs 7DYN (B): {S.rmsd(centroid, xb):.3f} A")

    print("\n" + "=" * 94)
    print("CHECK 6: block composition of the 9")
    for name, bd, _ in blocks:
        pass
    cum = 0
    counts = {}
    for name, bd, _ in blocks:
        lo, hi = cum, cum + bd["n"]
        c = int(((near9 >= lo) & (near9 < hi)).sum())
        counts[name] = c
        cum = hi
    for name, c in counts.items():
        print(f"  {name[-24:]:30s}: {c}/9")
    max_block = max(counts.values())
    print(f"  CHECK 6: {'FAILS (block artifact, one block >=6/9)' if max_block >= 6 else 'SURVIVES (no block dominates)'}")


if __name__ == "__main__":
    main()
