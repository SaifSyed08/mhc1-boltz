#!/usr/bin/env python
"""One answer per sequence: does the model resolve which deposited structure it was asked for?

For every group of validation records that share a peptide sequence (ignoring
phosphorylation), superpose all of them in a common groove frame and build the
full matrix of predicted-vs-deposited peptide RMSD.  Then ask, for each record,
which deposited structure its own prediction is actually closest to.

If the model is using its input, pred(i) is nearest truth(i) and the matrix has
its minimum on the diagonal.  If the model emits one conformer per sequence
regardless of what distinguishes the entries -- phosphorylation, a bound TCR,
an allele micropolymorphism -- then every row's minimum sits in the same column
and the diagonal is not special.  That is a basin collapse, and it is a
different failure from "the pose was never sampled".

All comparisons are in the groove frame (MHC heavy chains superposed).  No
peptide is superposed on another peptide.

Usage:
  python scripts/basin_collapse.py --ckpt conf_abrupt1b
  python scripts/basin_collapse.py --ckpt conf_pre --min-group 2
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

MODS = {"SEP": "SER", "TPO": "THR", "PTR": "TYR"}

AA1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEP": "s", "TPO": "t", "PTR": "y", "MSE": "M",
}


def kabsch(mob, ref):
    cm, cr = mob.mean(0), ref.mean(0)
    P, Q = mob - cm, ref - cr
    V, S, Wt = np.linalg.svd(P.T @ Q)
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(V @ Wt))])
    R = (V @ D @ Wt).T
    t = cr - R @ cm
    return R, t, float(np.sqrt((((R @ mob.T).T + t - ref) ** 2).sum(1).mean()))


class Rec:
    def __init__(self, rid, root):
        self.rid = rid
        d = np.load(root / rid / "coords.npz", allow_pickle=True)
        self.true = d["true"].astype(float)
        self.pred = d["pred"].astype(float)
        mask = d["resolved"].astype(bool)
        _, meta, _ = _ps.walk(rid)
        res = {}
        for m in meta:
            if m["mol_type"] == 0:
                res.setdefault(m["chain"], set()).add(m["pos"])
        counts = {c: len(v) for c, v in res.items()}
        self.pep_chain = min(counts, key=lambda c: counts[c])
        self.mhc_chain = max(counts, key=lambda c: counts[c])
        self.mhc = {}
        self.pep = {}
        for i, m in enumerate(meta):
            if m["name"] != "CA" or not m["present"] or not mask[i]:
                continue
            if m["chain"] == self.mhc_chain:
                self.mhc[m["pos"]] = i
            elif m["chain"] == self.pep_chain:
                self.pep[m["pos"]] = i
        seen, seq, mods = set(), [], []
        for m in meta:
            if m["chain"] == self.pep_chain and m["pos"] not in seen:
                seen.add(m["pos"])
                seq.append(m["resname"])
                if m["resname"] in MODS:
                    mods.append(f"P{m['pos'] + 1}{m['resname']}")
        self.seq = seq
        self.mods = mods
        self.key = "".join(AA1.get(r, "X") for r in seq)
        self.nseq = tuple(MODS.get(r, r) for r in seq)


def compare(a, Xa, b, Xb):
    """Superpose a's MHC onto b's MHC, return peptide CA RMSD and fit residual."""
    cp = sorted(set(a.mhc) & set(b.mhc))
    pp = sorted(set(a.pep) & set(b.pep))
    if len(cp) < 100 or len(pp) < 4:
        return None, None, len(cp), len(pp)
    R, t, fit = kabsch(Xa[[a.mhc[p] for p in cp]], Xb[[b.mhc[p] for p in cp]])
    if not np.isfinite(fit) or fit > 3.0:
        return None, fit, len(cp), len(pp)
    moved = (R @ Xa[[a.pep[p] for p in pp]].T).T + t
    ref = Xb[[b.pep[p] for p in pp]]
    return float(np.sqrt(((moved - ref) ** 2).sum(1).mean())), fit, len(cp), len(pp)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--min-group", type=int, default=2)
    ap.add_argument(
        "--pull-root",
        default=str(pathlib.Path.home() / "work" / "ls6-pull" / "eval_val99"),
    )
    args = ap.parse_args()

    root = pathlib.Path(args.pull_root) / args.ckpt / "structures"
    rids = sorted(p.name for p in root.iterdir() if (p / "coords.npz").exists())
    recs = []
    for rid in rids:
        try:
            recs.append(Rec(rid, root))
        except Exception as exc:
            print(f"  skip {rid}: {type(exc).__name__}: {exc}")

    groups = {}
    for r in recs:
        groups.setdefault(r.nseq, []).append(r)

    print(f"checkpoint {args.ckpt}: {len(recs)} records, "
          f"{len(groups)} distinct peptide sequences (phosphorylation ignored)")
    for k, g in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        tag = ",".join(r.rid for r in g)
        print(f"  {g[0].key} (len {len(k)}): {len(g)} record(s)  {tag}")
    print()

    any_group = False
    for nseq, g in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        if len(g) < args.min_group:
            continue
        any_group = True
        n = len(g)
        print("=" * 76)
        print(f"FAMILY {g[0].key}   n={n}   peptide = {' '.join(g[0].seq)}")
        for r in g:
            print(f"    {r.rid}: modifications = {', '.join(r.mods) or 'none'}")

        # crystal-vs-crystal
        print(f"\n  deposited vs deposited (groove frame, A):")
        hdr = "        " + "".join(f"{r.rid:>9s}" for r in g)
        print(hdr)
        cry = np.full((n, n), np.nan)
        for i, a in enumerate(g):
            row = f"  {a.rid:>6s}"
            for j, b in enumerate(g):
                v, fit, nc, npp = compare(a, a.true, b, b.true)
                if v is not None:
                    cry[i, j] = v
                row += f"{'  --  ' if i == j else f'{v:8.2f}' if v is not None else '     n/a'}"
            print(row)
        off = cry[~np.eye(n, dtype=bool)]
        off = off[np.isfinite(off)]
        if off.size:
            print(f"    deposited spread: min {off.min():.2f}, "
                  f"median {np.median(off):.2f}, max {off.max():.2f} A")

        # pred-vs-truth matrix
        print(f"\n  PREDICTED (rows) vs DEPOSITED (cols), mean over samples, A:")
        print(hdr + "     own    best   nearest")
        coll = []
        for i, a in enumerate(g):
            row = np.full(n, np.nan)
            for j, b in enumerate(g):
                vals = []
                for s in range(a.pred.shape[0]):
                    v, fit, nc, npp = compare(a, a.pred[s], b, b.true)
                    if v is not None:
                        vals.append(v)
                if vals:
                    row[j] = float(np.mean(vals))
            line = f"  {a.rid:>6s}"
            jbest = int(np.nanargmin(row)) if np.isfinite(row).any() else -1
            for j in range(n):
                cell = f"{row[j]:8.2f}" if np.isfinite(row[j]) else "     n/a"
                if j == jbest:
                    cell = cell[:-1] + "*"
                line += cell
            ok = (jbest == i)
            line += f"  {row[i]:7.2f} {row[jbest]:7.2f}   {g[jbest].rid}"
            line += "" if ok else "   <-- not its own"
            print(line)
            coll.append((a.rid, i, jbest, row))

        wrong = [c for c in coll if c[2] != c[1]]
        print(f"\n    predictions nearest their OWN deposited structure: "
              f"{n - len(wrong)}/{n}")
        if wrong:
            import collections
            tgt = collections.Counter(g[c[2]].rid for c in coll)
            win, cnt = tgt.most_common(1)[0]
            print(f"    most-attracted-to: {win} wins {cnt}/{n} rows")
            pen = [float(c[3][c[1]] - c[3][c[2]]) for c in wrong
                   if np.isfinite(c[3][c[1]]) and np.isfinite(c[3][c[2]])]
            if pen:
                print(f"    mean penalty for being in the wrong basin: "
                      f"{np.mean(pen):.2f} A (own minus nearest)")
        print()

    if not any_group:
        print(f"no sequence group with >= {args.min_group} records in this checkpoint")
    return 0


if __name__ == "__main__":
    sys.exit(main())
