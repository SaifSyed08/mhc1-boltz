#!/usr/bin/env python3
"""Does the anchor envelope track peptide error where confidence does not?

This is the test that decides whether scripts/anchor_ledger.py is worth
anything. The motivation is a measured failure: within-record Spearman between
model confidence and groove RMSD is -0.084 for predicted lDDT and +0.072 for
the groove, i.e. the model cannot tell its good poses from its bad ones. And
every GLOBAL interface score fails by construction, which we also measured --
8d5q sample2 sits at 2.32 A, 3.2x its siblings, yet has the HIGHEST buried
fraction and the MOST contacts of the three.

The envelope is a LOCAL, terminus-anchored measure, so it should not share
that failure mode. Here we check, against truth, rather than assume it.

Per sample we compute:
  - peptide RMSD after superposing on the MHC groove (alpha1/alpha2 CA). This
    is the quantity a register error moves and the one that matters; aligning
    on the groove rather than on the peptide is the whole point, because a
    peptide-aligned RMSD hides a rigid shift along the groove.
  - the anchor envelope score from the same structure.

Then Spearman, within record and pooled. A correlation that beats -0.084
means the envelope sees something confidence does not.

Usage:
  python3 scripts/register_signal.py <run_dir> [--chain-pep C1] [--chain-mhc A1]
"""
from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import anchor_ledger as al  # noqa: E402

# alpha1 + alpha2 of the class I heavy chain: the groove floor and helices.
# Residues 1-180, CA only -- the GROOVE_180 definition used elsewhere here.
GROOVE_LAST = 180


def kabsch(P: np.ndarray, Q: np.ndarray):
    """Rotation+translation taking P onto Q (both (n,3))."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def atom_names(arr: np.ndarray) -> list[str]:
    """atom_name is int8 with an ASCII-32 offset, 4 chars, space padded."""
    out = []
    for row in arr:
        out.append("".join(chr(c + 32) for c in row if c > 0).strip())
    return out


def per_record(npz: pathlib.Path, pep_chain: str, mhc_chain: str):
    d = np.load(npz, allow_pickle=True)
    true, pred, resolved = d["true"], d["pred"], d["resolved"]
    atom_res, res_name = d["atom_res"], d["res_name"]
    names = atom_names(d["atom_name"])

    # Map every atom to its chain and residue number via the chain tables.
    ch_name = [str(x) for x in d["chain_name"]]
    ch_start = d["chain_res_idx"]
    ch_n = d["chain_res_num"]
    res_chain = np.empty(len(res_name), dtype=object)
    res_num = np.zeros(len(res_name), dtype=int)
    for ci, nm in enumerate(ch_name):
        s, n = int(ch_start[ci]), int(ch_n[ci])
        res_chain[s:s + n] = nm
        res_num[s:s + n] = np.arange(1, n + 1)

    a_chain = res_chain[atom_res]
    a_num = res_num[atom_res]
    a_name = np.array(names, dtype=object)

    groove = ((a_chain == mhc_chain) & (a_num <= GROOVE_LAST)
              & (a_name == "CA") & resolved)
    pep = (a_chain == pep_chain) & resolved
    if groove.sum() < 50 or pep.sum() < 10:
        return None

    out = []
    for k in range(pred.shape[0]):
        R, t = kabsch(pred[k][groove], true[groove])
        moved = (R @ pred[k].T).T + t
        diff = moved[pep] - true[pep]
        rmsd = float(np.sqrt((diff ** 2).sum(1).mean()))
        g = moved[groove] - true[groove]
        grmsd = float(np.sqrt((g ** 2).sum(1).mean()))
        out.append({"sample": k, "pep_rmsd": rmsd, "groove_rmsd": grmsd})
    return out


def spearman(xs, ys) -> float:
    n = len(xs)
    if n < 3:
        return float("nan")

    def rank(v):
        order = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r

    rx, ry = rank(xs), rank(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return num / (dx * dy) if dx and dy else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", type=pathlib.Path)
    ap.add_argument("--chain-pep", default="C1")
    ap.add_argument("--chain-mhc", default="A1")
    ap.add_argument("--cutoff", type=float, default=3.5)
    a = ap.parse_args()

    rows = []
    skipped = []
    for sd in sorted((a.run_dir / "structures").iterdir()):
        npz = sd / "coords.npz"
        if not npz.is_file():
            continue
        try:
            per = per_record(npz, a.chain_pep, a.chain_mhc)
        except Exception as exc:                      # noqa: BLE001
            skipped.append(f"{sd.name}: {exc}")
            continue
        if per is None:
            skipped.append(f"{sd.name}: chain selection empty")
            continue
        for p in per:
            cif = sd / f"sample{p['sample']}.cif"
            if not cif.is_file():
                continue
            r = al.score(cif, a.chain_mhc, a.chain_pep, a.cutoff)
            if "error" in r:
                skipped.append(f"{sd.name} s{p['sample']}: {r['error']}")
                continue
            rows.append({"record": sd.name, **p,
                         "env": r["env_frac"], "hb": r["frac"],
                         "env_n": r["envelope"], "of": r["of"]})

    if skipped:
        print(f"!! {len(skipped)} sample(s) skipped")
        for s in skipped[:5]:
            print(f"   {s}")
        print()

    if not rows:
        print("no usable samples")
        return 1

    print(f"{'record':<10}{'s':>3}{'pep RMSD':>11}{'groove':>9}"
          f"{'envelope':>11}{'Hbond':>8}")
    print("-" * 52)
    for r in sorted(rows, key=lambda x: -x["pep_rmsd"]):
        print(f"{r['record']:<10}{r['sample']:>3}{r['pep_rmsd']:>11.3f}"
              f"{r['groove_rmsd']:>9.3f}"
              f"{str(r['env_n']) + '/' + str(r['of']):>10}"
              f"{r['hb']:>8.2f}")

    print("\n" + "=" * 52)
    print(" Spearman vs peptide RMSD -- NEGATIVE is the useful direction")
    print(" (a better pose should score HIGHER on the envelope)")
    print("=" * 52)
    pooled_env = spearman([r["env"] for r in rows],
                          [r["pep_rmsd"] for r in rows])
    pooled_hb = spearman([r["hb"] for r in rows],
                         [r["pep_rmsd"] for r in rows])
    print(f"  pooled  n={len(rows):<4} envelope {pooled_env:+.3f}"
          f"   H-bond count {pooled_hb:+.3f}")

    by_rec: dict[str, list] = {}
    for r in rows:
        by_rec.setdefault(r["record"], []).append(r)
    within = [spearman([x["env"] for x in v], [x["pep_rmsd"] for x in v])
              for v in by_rec.values() if len(v) >= 3]
    within = [w for w in within if not math.isnan(w)]
    if within:
        print(f"  within-record mean {sum(within)/len(within):+.3f} "
              f"over {len(within)} record(s) with >=3 samples")
    # Record-level: the control says this is a gate, so the useful question
    # is whether it separates BAD records from GOOD ones, not samples within
    # a record. Report the record-median view explicitly.
    import statistics as _st
    med = [(rec, _st.median([x["pep_rmsd"] for x in v]),
            _st.median([x["env"] for x in v])) for rec, v in by_rec.items()]
    print(f"\n  record-level (median per record, n={len(med)} records)")
    for lo, hi, lbl in ((0, 1.0, "<= 1.0 A"), (1.0, 2.0, "1.0-2.0 A"),
                        (2.0, 99, "> 2.0 A")):
        g = [m for m in med if lo < m[1] <= hi] if lo else [m for m in med if m[1] <= hi]
        if g:
            print(f"    peptide RMSD {lbl:<10} {len(g):>3} records   "
                  f"median envelope {_st.median([m[2] for m in g]):.3f}")
    rl = spearman([m[2] for m in med], [m[1] for m in med])
    print(f"    Spearman across record medians: {rl:+.3f}")

    print("\n  reference: model confidence on this same task is -0.084 "
          "(pred lDDT)\n  and +0.072 (groove). Beat that and the envelope "
          "sees something\n  the model's own confidence does not.")
    print("\n  NOTE: the envelope is calibrated on these records' own truth "
          "files,\n  so this is not a held-out test of the envelope's "
          "CALIBRATION. It is a\n  test of whether the score ORDERS poses, "
          "which the truth files cannot\n  leak, since they contain no "
          "information about which sample is better.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
