#!/usr/bin/env python3
"""Can an oracle-free score find the right-state samples among the 200?

`RESULT_the_basin_is_reachable_the_failure_is_selection.md` established that the
7CIR basin IS entered: 31/200 samples are nearer 7CIR than 7DYN and the best is
0.824 A, chemically intact. The model cannot tell which ones they are -- Boltz's
own confidence runs at rho = -0.08 against error. So the question is whether
anything computable FROM A PREDICTION ALONE can.

DESIGN FIXED BEFORE ANY FEATURE WAS COMPUTED
============================================

Every feature below is a function of one predicted structure (and, for
`atypicality`, of the ensemble it came from). None of them reads a crystal.
The list is closed: these seven and no others, so there is no room to keep
hunting until something works.

ORACLE-FREE (the real test)
  1 atypicality   mean peptide CA RMSD from this sample to every other sample.
                  HYPOTHESIS, stated in advance: the model collapses onto a
                  majority mode that is WRONG, so being an outlier should
                  predict being right -- a NEGATIVE rho against error.
  2 chem_intact   covalent-bond gate (check_chem_validity.violations), binary.
  3 clash         peptide heavy atoms within 2.2 A of a non-neighbour heavy atom.
  4 phos_partners N/O atoms within 3.5 A of any SEP4 phosphate oxygen. A buried
                  charge wants donors; generic, says nothing about WHICH donor.
  5 phos_arg_any  min distance from a phosphate O to a guanidinium N of ANY
                  peptide arginine. Generic: "is it paired at all".
  6 pep_strain    RMS deviation of peptide CA-CA virtual bonds from 3.80 A.

SEMI-ORACLE -- reported as a CEILING, never as a selector
  7 arg5_dist     min phosphate O to ARG5 guanidinium N specifically. ARG5 is
                  the partner in the 7CIR crystal (SEP4:O3P-ARG5:NE 3.32 A), so
                  this feature encodes the answer. It bounds what this family of
                  features could achieve; it is not a prospective score.

EVALUATION, also fixed in advance
  * Spearman rho of every feature against rmsd-to-7CIR over all 200, with Holm
    correction across the SIX oracle-free features.
  * 4-fold LEAVE-ONE-BLOCK-OUT. The four seed blocks are the folds, so the split
    is not a choice I make after seeing where the good samples are (they are in
    blocks 20261218 and 20261219; every fold is reported, so nothing is hidden).
    On the three training blocks, pick the single oracle-free feature with the
    largest |rho| and take its sign; apply it to rank the held-out block; report
    the top-1, top-5 and top-10 selected error.
  * Baselines on each held-out block: RANDOM (its mean, and E[min of k]) as the
    floor, ORACLE (its true min) as the ceiling.

A selector only counts if it beats RANDOM on held-out blocks it was not tuned on.
"""
import sys
import argparse

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import numpy as np                      # noqa: E402
import score_state_contrast as S        # noqa: E402
from cross_error_matrix import matrix   # noqa: E402
from salt_bridge_occupancy import atom_index, PHOS_O, GUAN_N   # noqa: E402

CLASH = 2.2
HB = 3.5
CA_CA = 3.80
SEP_POS = 3        # 0-indexed: SEP4 of the deposit
ARG5_POS = 4       # 0-indexed: ARG5 of the deposit
ORACLE_FREE = ["atypicality", "chem_intact", "clash", "phos_partners",
               "phos_arg_any", "pep_strain"]
SEMI_ORACLE = ["arg5_dist"]


def positions(rec):
    """position-in-peptide -> residue row, and the residue atom table."""
    idx = atom_index(rec)
    pm = S.peptide_map(rec)
    ca_to_pos = {v: k for k, v in pm.items()}
    pos_to_res = {}
    for ri, d in idx.items():
        ca = d.get("CA")
        if ca is not None and ca in ca_to_pos:
            pos_to_res[ca_to_pos[ca]] = ri
    return pos_to_res, idx, pm


def features(arm, pid):
    rec = S.Rec(pid, arm)
    ok, msg = rec.order_ok()
    if not ok:
        raise RuntimeError(f"{pid}: atom order unverified ({msg})")
    pos_to_res, idx, pm = positions(rec)
    n = rec.n

    phos = [idx[pos_to_res[SEP_POS]][a] for a in PHOS_O
            if SEP_POS in pos_to_res and a in idx[pos_to_res[SEP_POS]]]
    if not phos:
        raise RuntimeError(f"{pid}: no phosphate oxygens at peptide position {SEP_POS}")
    arg5 = [idx[pos_to_res[ARG5_POS]][a] for a in GUAN_N
            if ARG5_POS in pos_to_res and a in idx[pos_to_res[ARG5_POS]]]
    arg_any = []
    for p, ri in pos_to_res.items():
        if idx[ri].get("__name__") in ("ARG", "CIR"):
            arg_any += [idx[ri][a] for a in GUAN_N if a in idx[ri]]

    pep_atoms = sorted({a for ri in pos_to_res.values()
                        for k, a in idx[ri].items() if k != "__name__"})
    pep_set = set(pep_atoms)
    others = np.array([i for i in range(rec.pred.shape[1]) if i not in pep_set])
    pep_atoms = np.array(pep_atoms)
    ca_order = [pm[p] for p in sorted(pm)]

    out = {k: np.zeros(n) for k in ORACLE_FREE + SEMI_ORACLE}
    for k in range(n):
        P = rec.pred[k]
        po = P[phos]
        out["phos_partners"][k] = float((np.linalg.norm(
            P[others][None, :, :] - po[:, None, :], axis=-1) <= HB).any(axis=0).sum())
        out["phos_arg_any"][k] = (float(np.linalg.norm(
            P[arg_any][None, :, :] - po[:, None, :], axis=-1).min()) if arg_any else np.nan)
        out["arg5_dist"][k] = (float(np.linalg.norm(
            P[arg5][None, :, :] - po[:, None, :], axis=-1).min()) if arg5 else np.nan)
        d = np.linalg.norm(P[others][None, :, :] - P[pep_atoms][:, None, :], axis=-1)
        out["clash"][k] = float((d < CLASH).sum())
        cc = np.linalg.norm(np.diff(P[ca_order], axis=0), axis=1)
        out["pep_strain"][k] = float(np.sqrt(((cc - CA_CA) ** 2).mean()))

    from check_chem_validity import read_dump, violations
    for k in range(n):
        out["chem_intact"][k] = 0.0 if violations(read_dump(pid, arm, k)) else 1.0
    return out, rec, [pm[p] for p in sorted(pm)]


def atypicality(peps):
    """peps: (N, n_pos, 3) already in the common frame."""
    N = len(peps)
    D = np.zeros((N, N))
    for i in range(N):
        d = np.sqrt(((peps - peps[i]) ** 2).sum(-1).mean(-1))
        D[i] = d
    return D.sum(1) / (N - 1)


def spearman(x, y):
    from scipy.stats import spearmanr
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 5 or len(set(x[m])) < 2:
        return np.nan, np.nan
    r = spearmanr(x[m], y[m])
    return float(r.statistic), float(r.pvalue)


def holm(pvals, names):
    order = np.argsort(pvals)
    m = len(pvals)
    out = {}
    running = 0.0
    for rank, i in enumerate(order):
        adj = min(1.0, max(running, (m - rank) * pvals[i]))
        running = adj
        out[names[i]] = adj
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--arms", required=True)
    ap.add_argument("--a", default="7cir")
    ap.add_argument("--b", default="7dyn")
    args = ap.parse_args()
    arms = [s.strip() for s in args.arms.split(",") if s.strip()]

    print(__doc__)
    F = {k: [] for k in ORACLE_FREE + SEMI_ORACLE}
    err, blk = [], []
    allpep = []
    mats = []
    for bi, arm in enumerate(arms):
        ad = args.root.rstrip("/") + "/" + arm
        m = matrix(ad, args.a, args.b)
        f, rec, caidx = features(ad, args.a)
        # peptide coords in the same common frame matrix() built
        ra, rb = S.Rec(args.a, ad), S.Rec(args.b, ad)
        ga, gb = ra.groove_map(), rb.groove_map()
        sg = sorted(set(ga) & set(gb))
        GA = np.array([ga[k] for k in sg])
        ref = ra.true[GA]
        pa, pb = S.peptide_map(ra), S.peptide_map(rb)
        sp = sorted(set(pa) & set(pb))
        PA = np.array([pa[k] for k in sp])
        peps = np.stack([S.kabsch(ra.pred[k][GA], ref)(ra.pred[k][PA])
                         for k in range(m["n"])])
        f["atypicality"] = atypicality(peps)
        for k in F:
            F[k].append(f[k])
        err.append(m["AA"]); blk.append(np.full(m["n"], bi)); allpep.append(peps)
        mats.append(m)
        print(f"  block {arm[-8:]}: n={m['n']}")

    F = {k: np.concatenate(v) for k, v in F.items()}
    err = np.concatenate(err); blk = np.concatenate(blk)
    N = len(err)

    print()
    print("=" * 96)
    print(f"1. SPEARMAN rho AGAINST rmsd-to-{args.a.upper()}, all N={N}")
    print(f"   {'feature':16s} {'rho':>7s} {'p':>10s} {'Holm p':>10s}  reading")
    ps, rs = [], {}
    for k in ORACLE_FREE:
        r, p = spearman(F[k], err)
        rs[k] = (r, p); ps.append(p)
    hp = holm(np.array(ps), ORACLE_FREE)
    for k in ORACLE_FREE:
        r, p = rs[k]
        sig = "SURVIVES Holm" if hp[k] < 0.05 else ""
        print(f"   {k:16s} {r:7.3f} {p:10.2e} {hp[k]:10.2e}  {sig}")
    for k in SEMI_ORACLE:
        r, p = spearman(F[k], err)
        print(f"   {k:16s} {r:7.3f} {p:10.2e} {'--':>10s}  SEMI-ORACLE, ceiling only")
    print("   (negative rho = higher feature value means LOWER error = better)")

    # RELATIVE-ERROR TEST + sign DIAGNOSTIC.
    #
    # CORRECTED 2026-12-17. An earlier version of this block called the opposite-
    # sign condition a GATE and declared same-sign features invalid. That was
    # wrong: a feature can predict the state while correlating with both absolute
    # errors in the same direction (-0.5 against A and -0.1 against B moves
    # Delta = rmsd(A) - rmsd(B) without changing sign). The NECESSARY quantity is
    # the correlation with Delta; the sign pattern is only a diagnostic of WHY a
    # feature moves. Testing the wrong quantity ranked these six features almost
    # exactly backwards -- see reports/RESULT_the_selector_fails_and_why.md C1.
    AAe = err
    ABe = np.concatenate([m["AB"] for m in mats])
    Delta = AAe - ABe
    print()
    print("   RELATIVE-ERROR TEST (the necessary one) + sign diagnostic")
    print(f"   {'feature':16s} {'vs A':>7s} {'vs B':>7s} {'vs DELTA':>9s} {'p':>9s}  verdict / why it moves")
    for k in ORACLE_FREE + SEMI_ORACLE:
        r1, _ = spearman(F[k], AAe)
        r2, _ = spearman(F[k], ABe)
        rd, pd = spearman(F[k], Delta)
        why = "pushes off both truths" if not ((r1 < 0 < r2) or (r2 < 0 < r1)) \
              else "trades one truth for the other"
        v = ("SELECTS THE STATE" if pd < 0.05 else "no state signal") + f" ({why})"
        print(f"   {k:16s} {r1:+7.3f} {r2:+7.3f} {rd:+9.3f} {pd:9.2e}  {v}")
        if k == SEMI_ORACLE[0]:
            print(f"   {'':16s} {'':7s} {'':7s} {'':9s} {'':9s}  "
                  f"(semi-oracle PROXY, not a ceiling; the ceiling is rho(true rmsd, Delta))")

    print()
    print("=" * 96)
    print("2. LEAVE-ONE-BLOCK-OUT SELECTION. All four folds reported.")
    print(f"   {'held out':10s} {'picked on train':16s} {'rho_tr':>7s} | "
          f"{'top1':>7s} {'top5':>7s} {'top10':>7s} | {'random':>7s} {'r_min5':>7s} "
          f"{'r_min10':>7s} | {'oracle':>7s}")
    rng = np.random.default_rng(20261217)
    wins = 0
    for b in range(len(arms)):
        tr, te = blk != b, blk == b
        best, bestr = None, 0.0
        for k in ORACLE_FREE:
            r, _ = spearman(F[k][tr], err[tr])
            if np.isfinite(r) and abs(r) > abs(bestr):
                best, bestr = k, r
        v = F[best][te]
        e = err[te]
        sgn = 1.0 if bestr > 0 else -1.0     # rank ascending by sgn*feature
        order = np.argsort(sgn * v)
        t1, t5, t10 = e[order[0]], e[order[:5]].min(), e[order[:10]].min()
        rnd = float(e.mean())
        r5 = float(np.mean([e[rng.choice(len(e), 5, replace=False)].min() for _ in range(5000)]))
        r10 = float(np.mean([e[rng.choice(len(e), 10, replace=False)].min() for _ in range(5000)]))
        if t1 < rnd:
            wins += 1
        print(f"   {arms[b][-8:]:10s} {best:16s} {bestr:7.3f} | "
              f"{t1:7.3f} {t5:7.3f} {t10:7.3f} | {rnd:7.3f} {r5:7.3f} {r10:7.3f} | "
              f"{e.min():7.3f}")
    print(f"   folds where top-1 beat the random baseline: {wins}/{len(arms)}")
    print()
    print("   A selector counts only if it beats RANDOM on blocks it was not tuned on.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
