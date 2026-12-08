#!/usr/bin/env python
"""Does the phosphate reach the output?

7CIQ and 7DYN carry the SAME peptide sequence (RRFSRSPIRR) on the same allele
and differ only in phosphorylation state (7DYN has SEP at P4 and P6).  The
crystals adopt different peptide conformations.  So the pair is a controlled
test of chemical conditioning:

  crystal divergence   = how far apart the two deposited peptides are
  predicted divergence = how far apart the model's two answers are
  response ratio       = predicted / crystal

A ratio near 0 means the model returns essentially the same structure whichever
chemistry it is given -- the phosphate is not reaching the output, i.e. a
conditioning failure.  A ratio near 1 with the wrong *direction* means the
signal arrives but the learned prior sends it the wrong way.  Those are
different diagnoses with different fixes, which is the point of measuring it.

Everything is done in a groove frame: the MHC heavy chains are superposed on
each other and the peptides are then compared where they sit.  No peptide is
ever superposed on another peptide here.

Usage:
  python scripts/conditioning_test.py --a 7ciq --b 7dyn --ckpt conf_pre
"""
import argparse
import importlib.util
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("pred_sasa", HERE / "pred_sasa.py")
_ps = importlib.util.module_from_spec(_spec)
_saved = sys.argv
sys.argv = [sys.argv[0]]
_spec.loader.exec_module(_ps)
sys.argv = _saved


def kabsch(mob, ref):
    """Rotation+translation taking mob onto ref. Returns (R, t, rmsd)."""
    cm, cr = mob.mean(0), ref.mean(0)
    P, Q = mob - cm, ref - cr
    V, S, Wt = np.linalg.svd(P.T @ Q)
    d = np.sign(np.linalg.det(V @ Wt))
    D = np.diag([1.0, 1.0, d])
    R = (V @ D @ Wt).T
    t = cr - R @ cm
    fit = (R @ mob.T).T + t
    return R, t, float(np.sqrt(((fit - ref) ** 2).sum(1).mean()))


def layout(rid):
    """Return (meta, mhc_chain, pep_chain)."""
    _, meta, _ = _ps.walk(rid)
    res = {}
    for m in meta:
        if m["mol_type"] == 0:
            res.setdefault(m["chain"], set()).add(m["pos"])
    counts = {c: len(v) for c, v in res.items()}
    pep = min(counts, key=lambda c: counts[c])
    mhc = max(counts, key=lambda c: counts[c])
    return meta, mhc, pep, counts


def ca_index(meta, chain, mask):
    """Ordered list of (pos, atom_index) for backbone CA of one chain."""
    out = []
    for i, m in enumerate(meta):
        if m["chain"] == chain and m["name"] == "CA" and m["present"] and mask[i]:
            out.append((m["pos"], i))
    out.sort()
    return out


def seq_of(meta, chain):
    seen, seq = set(), []
    for m in meta:
        if m["chain"] == chain and m["pos"] not in seen:
            seen.add(m["pos"])
            seq.append(m["resname"])
    return seq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", default="7ciq")
    ap.add_argument("--b", default="7dyn")
    ap.add_argument("--ckpt", default="conf_pre")
    ap.add_argument(
        "--pull-root",
        default=str(pathlib.Path.home() / "work" / "ls6-pull" / "eval_val99"),
    )
    args = ap.parse_args()

    root = pathlib.Path(args.pull_root) / args.ckpt / "structures"

    data, meta, mhc, pep, seq = {}, {}, {}, {}, {}
    for key, rid in (("a", args.a), ("b", args.b)):
        d = np.load(root / rid / "coords.npz", allow_pickle=True)
        data[key] = d
        mk = d["resolved"].astype(bool)
        m, hc, pc, counts = layout(rid)
        meta[key] = (m, mk)
        mhc[key], pep[key] = hc, pc
        seq[key] = seq_of(m, pc)
        print(f"{rid:6s} ckpt={args.ckpt}  chain sizes {counts}  "
              f"MHC=chain {hc}  peptide=chain {pc}  samples={d['pred'].shape[0]}")
        print(f"       peptide = {' '.join(seq[key])}")

    # --- sequence control -------------------------------------------------
    sa, sb = seq["a"], seq["b"]
    norm = lambda s: ["SER" if r == "SEP" else
                      "THR" if r == "TPO" else
                      "TYR" if r == "PTR" else r for r in s]
    print()
    if len(sa) != len(sb):
        print(f"!! lengths differ ({len(sa)} vs {len(sb)}) -- not a controlled pair")
        return 1
    if norm(sa) != norm(sb):
        print("!! sequences differ beyond phosphorylation -- not a controlled pair")
        print(f"   {norm(sa)}\n   {norm(sb)}")
        return 1
    diffs = [(i + 1, x, y) for i, (x, y) in enumerate(zip(sa, sb)) if x != y]
    print(f"CONTROL OK: identical sequence up to phosphorylation; "
          f"differences = {', '.join(f'P{i} {x}->{y}' for i, x, y in diffs) or 'none'}")

    # --- groove frame: superpose A's MHC onto B's MHC ----------------------
    ma, mka = meta["a"]
    mb, mkb = meta["b"]
    ca_a = ca_index(ma, mhc["a"], mka)
    ca_b = ca_index(mb, mhc["b"], mkb)
    common = sorted(set(p for p, _ in ca_a) & set(p for p, _ in ca_b))
    ia = {p: i for p, i in ca_a}
    ib = {p: i for p, i in ca_b}
    Ia = [ia[p] for p in common]
    Ib = [ib[p] for p in common]
    if len(common) < 100:
        print(f"!! only {len(common)} shared MHC CA -- refusing to fit")
        return 1

    pa = sorted(set(p for p, _ in ca_index(ma, pep["a"], mka))
                & set(p for p, _ in ca_index(mb, pep["b"], mkb)))
    jA = {p: i for p, i in ca_index(ma, pep["a"], mka)}
    jB = {p: i for p, i in ca_index(mb, pep["b"], mkb)}
    Ja = [jA[p] for p in pa]
    Jb = [jB[p] for p in pa]

    print(f"groove fit on {len(common)} shared MHC CA; "
          f"peptide compared on {len(pa)} shared CA (positions "
          f"{', '.join('P%d' % (p + 1) for p in pa)})")

    def diverge(Xa, Xb):
        """Superpose A's MHC onto B's MHC, then peptide CA distance."""
        R, t, fit = kabsch(Xa[Ia], Xb[Ib])
        if not np.isfinite(fit) or fit > 3.0:
            return None, fit
        moved = (R @ Xa[Ja].T).T + t
        return float(np.sqrt(((moved - Xb[Jb]) ** 2).sum(1).mean())), fit

    Ta = data["a"]["true"].astype(float)
    Tb = data["b"]["true"].astype(float)
    cry, fit = diverge(Ta, Tb)
    print(f"\n  groove superposition residual: {fit:.3f} A")
    print(f"  CRYSTAL divergence   {args.a} vs {args.b}:  {cry:.3f} A")

    Pa = data["a"]["pred"].astype(float)
    Pb = data["b"]["pred"].astype(float)
    pairs = []
    for i in range(Pa.shape[0]):
        for j in range(Pb.shape[0]):
            v, _ = diverge(Pa[i], Pb[j])
            if v is not None:
                pairs.append(v)
    pred = float(np.mean(pairs))
    print(f"  PREDICTED divergence (mean of {len(pairs)} sample pairs): {pred:.3f} A"
          f"   [min {min(pairs):.3f}, max {max(pairs):.3f}]")
    print(f"\n  RESPONSE RATIO = {pred / cry:.3f}"
          f"   (0 = ignores the chemistry entirely, 1 = moves as much as the crystals do)")

    # --- within-record spread, so the ratio has a floor -------------------
    def spread(P, J, I):
        vals = []
        for i in range(P.shape[0]):
            for j in range(i + 1, P.shape[0]):
                R, t, f = kabsch(P[i][I], P[j][I])
                moved = (R @ P[i][J].T).T + t
                vals.append(float(np.sqrt(((moved - P[j][J]) ** 2).sum(1).mean())))
        return float(np.mean(vals)) if vals else float("nan")

    sa_ = spread(Pa, Ja, Ia)
    sb_ = spread(Pb, Jb, Ib)
    print(f"\n  sampling noise floor: within-{args.a} {sa_:.3f} A, "
          f"within-{args.b} {sb_:.3f} A")
    print(f"  --> the between-chemistry signal is "
          f"{pred / max(sa_, sb_):.2f}x the larger within-chemistry noise")
    if pred < max(sa_, sb_):
        print("  --> changing the chemistry moves the answer LESS than redrawing "
              "the same chemistry does")

    # --- direction: which crystal does each prediction prefer? ------------
    print(f"\n  direction check (each prediction vs BOTH crystals, groove frame):")
    for key, rid, P in (("a", args.a, Pa), ("b", args.b, Pb)):
        m, mk = meta[key]
        hc, pc = mhc[key], pep[key]
        cak = ca_index(m, hc, mk)
        pek = ca_index(m, pc, mk)
        ik = {p: i for p, i in cak}
        jk = {p: i for p, i in pek}
        for tgt, Tt, mt in (("a", Ta, "a"), ("b", Tb, "b")):
            mm, mmk = meta[tgt]
            cat = ca_index(mm, mhc[tgt], mmk)
            pet = ca_index(mm, pep[tgt], mmk)
            it = {p: i for p, i in cat}
            jt = {p: i for p, i in pet}
            cp = sorted(set(ik) & set(it))
            pp = sorted(set(jk) & set(jt))
            I1 = [ik[p] for p in cp]
            I2 = [it[p] for p in cp]
            J1 = [jk[p] for p in pp]
            J2 = [jt[p] for p in pp]
            vals = []
            for s in range(P.shape[0]):
                R, t, f = kabsch(P[s][I1], Tt[I2])
                moved = (R @ P[s][J1].T).T + t
                vals.append(float(np.sqrt(((moved - Tt[J2]) ** 2).sum(1).mean())))
            label = args.a if tgt == "a" else args.b
            print(f"    pred({rid}) vs truth({label}): "
                  f"mean {np.mean(vals):.3f} A  per-sample "
                  f"{[round(v, 2) for v in vals]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
