#!/usr/bin/env python3
"""Positive control: does the anchor envelope detect a register shift at all?

The signal test in RESULT_anchor_envelope.md was inconclusive, and the most
likely benign reason is that the test set contains almost no register errors --
peptide RMSD spans 1.01-3.06 A there, while a true one-residue shift is ~3.5 A.
A correlation measured on a set with no positives measures noise.

So construct the positives. This does not need a GPU and does not need the
model to make the mistake.

A register shift means each peptide residue sits one slot off in the groove:
the residue the model believes is P1 occupies the place of the crystal's P2.
The geometric consequence, which is what the envelope sees, is that the atoms
treated as the peptide's N-terminal amine and C-terminal carboxylate are the
ones belonging to the NEIGHBOURING residue. So the control is built by
re-anchoring which peptide residue is read as the terminus, using the crystal's
own coordinates, and leaving the MHC untouched (a shifted peptide does not
move the heavy chain).

shift 0 is the crystal and must score 8/8 -- that is the calibration.
shift +-1 is a one-residue register error. If the envelope cannot tell those
apart, the measure is dead and the inconclusive correlation was the measure's
fault, not the test set's. If it can, the measure works and the earlier test
simply had no positives to find.

Usage:
  python3 scripts/register_shift_control.py <run_dir> [--chain-mhc A1]
                                                      [--chain-pep C1]
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import anchor_ledger as al  # noqa: E402
from register_signal import atom_names  # noqa: E402


def load_record(npz: pathlib.Path, mhc: str, pep: str):
    d = np.load(npz, allow_pickle=True)
    true, resolved = d["true"], d["resolved"]
    atom_res = d["atom_res"]
    res_name = d["res_name"]
    names = np.array(atom_names(d["atom_name"]), dtype=object)

    ch_name = [str(x) for x in d["chain_name"]]
    ch_start, ch_n = d["chain_res_idx"], d["chain_res_num"]
    res_chain = np.empty(len(res_name), dtype=object)
    res_num = np.zeros(len(res_name), dtype=int)
    for ci, nm in enumerate(ch_name):
        s, n = int(ch_start[ci]), int(ch_n[ci])
        res_chain[s:s + n] = nm
        res_num[s:s + n] = np.arange(1, n + 1)

    # MHC side: the canonical donor atoms, by residue number.
    mhc_atoms: dict[int, dict[str, np.ndarray]] = {}
    mhc_name: dict[int, str] = {}
    for ri in range(len(res_name)):
        if res_chain[ri] != mhc:
            continue
        sel = (atom_res == ri) & resolved
        if not sel.any():
            continue
        mhc_name[int(res_num[ri])] = str(res_name[ri])
        mhc_atoms[int(res_num[ri])] = {
            str(names[i]): true[i] for i in np.flatnonzero(sel)
        }

    # Peptide side: residues in order, each with its atoms.
    pep_res = []
    for ri in range(len(res_name)):
        if res_chain[ri] != pep:
            continue
        sel = (atom_res == ri) & resolved
        if not sel.any():
            continue
        pep_res.append((int(res_num[ri]), str(res_name[ri]),
                        {str(names[i]): true[i] for i in np.flatnonzero(sel)}))
    pep_res.sort(key=lambda x: x[0])
    return mhc_atoms, mhc_name, pep_res


def ledger_for(mhc_atoms, mhc_name, pep_res, shift: int, cutoff: float):
    """Score with the terminus read `shift` residues off its true slot."""
    # Both terminus references move INWARD by `shift`. A rigid slide would
    # walk the C-terminal index off the end of the peptide, which is not a
    # coordinate the crystal has; what the POCKETS see under a register error
    # is the atoms of the neighbouring slot, and that is what is simulated
    # here. shift 1 therefore means "the A pocket reads P2's amine and the F
    # pocket reads P(n-1)'s carboxyl", which is the anchor-site signature of a
    # one-residue error and stays inside the observed structure.
    n = len(pep_res)
    i_first = 0 + shift
    i_last = (n - 1) - shift
    if not (0 <= i_first < n and 0 <= i_last < n and i_first < i_last):
        return None
    first_at = pep_res[i_first][2]
    last_at = pep_res[i_last][2]

    targets = {}
    if "N" in first_at:
        targets["NTERM"] = [first_at["N"]]
    if "O" in first_at:
        targets["P1_O"] = [first_at["O"]]
    ct = [last_at[a] for a in ("O", "OXT") if a in last_at]
    if ct:
        targets["CTERM"] = ct

    in_env = applicable = hb = 0
    for pos, expect, atoms, tgt, conserved in al.LEDGER:
        if pos not in mhc_atoms or mhc_name.get(pos) != expect:
            continue                      # polymorphic or absent: not scored
        tc = targets.get(tgt)
        if not tc:
            continue
        at = mhc_atoms[pos]
        best = None
        for a in atoms:
            if a in at:
                for t in tc:
                    dd = float(np.linalg.norm(at[a] - t))
                    best = dd if best is None or dd < best else best
        if best is None:
            continue
        applicable += 1
        in_env += int(al.in_envelope(expect, pos, best))
        hb += int(best <= cutoff)
    if not applicable:
        return None
    return {"env": in_env, "of": applicable, "hb": hb,
            "frac": in_env / applicable}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", type=pathlib.Path)
    ap.add_argument("--chain-mhc", default="A1")
    ap.add_argument("--chain-pep", default="C1")
    ap.add_argument("--cutoff", type=float, default=3.5)
    a = ap.parse_args()

    shifts = (0, 1, 2, 3)
    agg: dict[int, list] = {s: [] for s in shifts}
    rows = []
    for sd in sorted((a.run_dir / "structures").iterdir()):
        npz = sd / "coords.npz"
        if not npz.is_file():
            continue
        try:
            mhc_atoms, mhc_name, pep_res = load_record(
                npz, a.chain_mhc, a.chain_pep)
        except Exception:                                  # noqa: BLE001
            continue
        if len(pep_res) < 8 or not mhc_atoms:
            continue
        got = {}
        for s in shifts:
            r = ledger_for(mhc_atoms, mhc_name, pep_res, s, a.cutoff)
            if r:
                agg[s].append(r["frac"])
                got[s] = r
        if 0 in got:
            rows.append((sd.name, len(pep_res), got))

    if not rows:
        print("no usable records")
        return 1

    hdr = "".join(f"{('shift %+d' % s):>12}" for s in shifts)
    print(f"{'record':<10}{'len':>4}{hdr}")
    print("-" * (14 + 12 * len(shifts)))
    for name, plen, got in rows:
        cells = ""
        for s in shifts:
            cells += (f"{got[s]['env']}/{got[s]['of']:<10}"
                      if s in got else f"{'--':>12}")
        print(f"{name:<10}{plen:>4}{cells}")

    print("\n" + "=" * (14 + 12 * len(shifts)))
    print(f"{'mean envelope fraction':<30}", end="")
    for s in shifts:
        v = agg[s]
        print(f"{(sum(v)/len(v) if v else float('nan')):>11.3f} ", end="")
    print()
    print(f"{'n records':<30}", end="")
    for s in shifts:
        print(f"{len(agg[s]):>11} ", end="")
    print("\n")
    if agg[0] and agg[1]:
        d0 = sum(agg[0]) / len(agg[0])
        d1 = sum(agg[1]) / len(agg[1])
        print(f" shift 0 (crystal)      {d0:.3f}")
        print(f" shift +1 (register)    {d1:.3f}")
        print(f" separation             {d0 - d1:+.3f}")
        print("\n A large positive separation means the envelope DOES detect a "
              "one-residue\n shift, and the inconclusive correlation in "
              "RESULT_anchor_envelope.md was a\n test set without positives. "
              "A separation near zero means the measure is\n dead and the "
              "correlation was its own fault.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
