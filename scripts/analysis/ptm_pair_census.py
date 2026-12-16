#!/usr/bin/env python3
"""Which modified-residue records form MATCHED PAIRS, and which side of the cutoff they sit on.

`RESULT_available_ptm_records.md` counted modification CODES across 1,084 deposits and said
plainly what it did not do: it never checked whether the modified residue sits in the PEPTIDE
chain or the heavy chain, and it never looked for pairs. Both gate real work:

  * a modification on the MHC is a different experiment from one on the antigen;
  * "train on more pairs" has no denominator until the pairs are counted;
  * and the pre-/post-cutoff split decides which pairs can TEST a model and which can only
    train one (`finetune_capacity.py` refuses post-cutoff pairs by design).

A PAIR here is two deposits whose peptides agree after mapping each modified residue back to
its parent (CIR->ARG, SEP->SER, TPO->THR, PTR->TYR, CSO->CYS, FME->MET), where the two differ
in their actual modification pattern. That is the only comparison in which the model's input
changes and the correct answer may change with it.

Chain assignment: the peptide is the SHORTEST protein-polymer chain in the deposit. Printed
per record so a wrong call is visible rather than silent.
"""
import sys
import json
import argparse
import pathlib
from collections import defaultdict

import numpy as np

PARENT = {"CIR": "ARG", "SEP": "SER", "TPO": "THR", "PTR": "TYR",
          "CSO": "CYS", "FME": "MET", "NIY": "TYR", "PCA": "GLN",
          "MSE": "MET", "ACE": None, "MYR": None}
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def decode(v):
    return v.decode() if isinstance(v, bytes) else str(v)


def read(path):
    d = np.load(path, allow_pickle=True)
    res, ch = d["residues"], d["chains"]
    cf, rf = ch.dtype.names, res.dtype.names
    mol = next((f for f in ("mol_type", "moltype", "type") if f in cf), None)
    rstart = next((f for f in ("res_idx", "residue_idx", "first_residue") if f in cf), None)
    rnum = next((f for f in ("res_num", "residue_num", "n_residues") if f in cf), None)
    if None in (mol, rstart, rnum):
        raise RuntimeError(f"chain fields {cf}")
    chains = []
    for i in range(len(ch)):
        if int(ch[mol][i]) != 0:          # protein polymer only
            continue
        a0, n = int(ch[rstart][i]), int(ch[rnum][i])
        names = [decode(res["name"][k]) for k in range(a0, a0 + n)]
        std = [bool(res["is_standard"][k]) for k in range(a0, a0 + n)] \
            if "is_standard" in rf else [nm in AA3 for nm in names]
        chains.append({"idx": i, "names": names, "std": std, "n": n})
    if not chains:
        raise RuntimeError("no protein chains")
    pep = min(chains, key=lambda c: c["n"])
    return chains, pep


def parent_seq(names):
    out = []
    for nm in names:
        p = PARENT.get(nm, nm)
        if p is None:
            continue
        out.append(AA3.get(p, "X"))
    return "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="data/processed/structures")
    ap.add_argument("--meta", default="data/rcsb_meta.json")
    ap.add_argument("--cutoff", default="2021-09-30")
    ap.add_argument("--codes", default="CIR,SEP,TPO,PTR,CSO,FME")
    args = ap.parse_args()
    codes = set(args.codes.split(","))

    released = {}
    mp = pathlib.Path(args.meta)
    if mp.exists():
        try:
            raw = json.loads(mp.read_text())
            for k, v in (raw.items() if isinstance(raw, dict) else []):
                if not isinstance(v, dict):
                    continue
                ai = v.get("rcsb_accession_info") or {}
                date = (ai.get("initial_release_date")
                        or v.get("released") or v.get("release_date"))
                if date:
                    released[k.lower()] = str(date)[:10]
        except Exception as exc:                                  # noqa: BLE001
            print(f"  (meta unreadable: {exc})")

    print(__doc__)
    recs = sorted(pathlib.Path(args.dir).glob("*.npz"))
    print(f"scanning {len(recs)} deposits for {sorted(codes)}\n")

    groups = defaultdict(list)
    rows = []
    all_recs = {}
    for p in recs:
        pid = p.stem
        try:
            chains, pep = read(p)
        except Exception:                                         # noqa: BLE001
            continue
        pep_mods = sorted({nm for nm in pep["names"] if nm in codes})
        other_mods = sorted({nm for c in chains if c["idx"] != pep["idx"]
                             for nm in c["names"] if nm in codes})
        key = parent_seq(pep["names"])
        # EVERY record is grouped, modified or not. Grouping only the modified ones
        # (the first version of this script) makes an unmodified partner unfindable,
        # which is the single thing the census exists to look for.
        groups[key].append(pid)
        all_recs[pid] = (pid, pep["n"], key, pep_mods, other_mods,
                         released.get(pid, "?"))
        if not pep_mods and not other_mods:
            continue
        rows.append(all_recs[pid])

    print(f"{'pdb':6s} {'len':>3s} {'released':10s} {'peptide mods':16s} "
          f"{'MHC-side mods':16s} parent sequence")
    for pid, n, key, pm, om, rel in rows:
        side = "post" if rel != "?" and rel > args.cutoff else (
            "PRE " if rel != "?" else "    ")
        print(f"{pid:6s} {n:3d} {rel:10s} {side} {','.join(pm) or '-':14s} "
              f"{','.join(om) or '-':16s} {key}")

    print("\n=== MATCHED PAIRS (same parent peptide, different modification pattern) ===")
    byrec = all_recs
    found = 0
    for key, pids in sorted(groups.items()):
        if len(pids) < 2:
            continue
        pats = {pid: tuple(byrec[pid][3]) for pid in pids if pid in byrec}
        if len(set(pats.values())) < 2:
            continue
        found += 1
        print(f"\n  {key}  ({len(pids)} deposits)")
        for pid in pids:
            if pid not in byrec:
                continue
            r = byrec[pid]
            side = "post" if r[5] != "?" and r[5] > args.cutoff else (
                "PRE " if r[5] != "?" else "  ? ")
            print(f"     {pid}  {side}  rel {r[5]}  pep mods: {','.join(r[3]) or 'NONE'}")
    if not found:
        print("  none")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
