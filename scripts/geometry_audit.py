#!/usr/bin/env python3
"""Chemical validity of a predicted peptide backbone, as a committed script.

WHY THIS EXISTS. The most categorical result in this project -- 3/3/8
out-of-range peptide bonds in the phospho arms against 0 in all four
non-phospho arms, a spurious terminal OXT on an internal residue in 5/5
samples, worst clash 0.40 A -- was computed once, ad hoc, and never committed.
A central table resting on an uncommitted calculation is the same failure class
as the patch file that silently reverted every fix: the number exists, nothing
reproduces it. Found by audit 2026-12-10.

WHAT IT MEASURES, on output coordinates only. No truth, no deposit, no model.
Each is a fact about chemistry, not a comparison to an answer:

  * peptide bond C(i)-N(i+1). Ideal 1.329 A; anything outside [1.20, 1.50] is
    not a peptide bond. This is the headline violation.
  * internal OXT. OXT is the terminal carboxyl oxygen. On any residue except
    the last it is chemically impossible, and its presence means a free-amino-acid
    reference conformer was emitted without pruning the leaving atoms.
  * CA-CA(i+1) distance. 3.80 A trans, ~2.9 A cis. Outside [2.7, 4.1] the chain
    is broken regardless of what the C-N says.
  * N-CA and CA-C, the intra-residue backbone bonds. Ideal 1.458 and 1.525.
  * heavy-atom clashes below a van der Waals floor, excluding bonded neighbours.

THE CONTROL THAT DECIDES EVERYTHING. If standard residues violate at a
comparable rate, these models are simply loose about backbone geometry and the
missing-frame mechanism explains nothing. Run --baseline over arms that contain
no modified residue before quoting any violation count. The local evidence says
that baseline is 0, but that is one scaffold and one checkpoint.
"""
from __future__ import annotations

import argparse
import collections
import math
import pathlib
import sys

# Accepted ranges. Stated here rather than imported so the numbers this script
# prints do not depend on a library's idea of ideal geometry.
PEPTIDE_BOND = (1.20, 1.50)      # C(i)-N(i+1), ideal 1.329
CA_CA = (2.70, 4.10)             # ideal 3.80 trans
N_CA = (1.30, 1.60)              # ideal 1.458
CA_C = (1.40, 1.70)              # ideal 1.525
CLASH = 2.20                     # heavy-atom floor, excluding bonded pairs
BACKBONE = ("N", "CA", "C", "O")


def read_pdb(path: pathlib.Path, chain: str):
    """chain -> ordered list of (resnum, resname, {atom: (x,y,z)})."""
    res: dict[int, tuple[str, dict]] = {}
    order: list[int] = []
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[21] != chain:
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        name = line[12:16].strip()
        resn = line[17:20].strip()
        try:
            num = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        if num not in res:
            res[num] = (resn, {})
            order.append(num)
        res[num][1][name] = xyz
    return [(n, res[n][0], res[n][1]) for n in order]


def dist(a, b) -> float:
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))


def audit(residues) -> dict:
    out = collections.defaultdict(list)
    n = len(residues)
    for i, (num, resn, at) in enumerate(residues):
        last = i == n - 1
        if "OXT" in at and not last:
            out["internal_OXT"].append(f"{resn}{num}")
        for nm, (lo, hi) in (("N_CA", N_CA), ("CA_C", CA_C)):
            a, b = nm.split("_")
            a = a if a != "CA" else "CA"
            pair = ("N", "CA") if nm == "N_CA" else ("CA", "C")
            if pair[0] in at and pair[1] in at:
                d = dist(at[pair[0]], at[pair[1]])
                if not lo <= d <= hi:
                    out[nm].append(f"{resn}{num} {d:.3f}")
        if not last:
            nxt_num, nxt_resn, nxt = residues[i + 1]
            if "C" in at and "N" in nxt:
                d = dist(at["C"], nxt["N"])
                if not PEPTIDE_BOND[0] <= d <= PEPTIDE_BOND[1]:
                    out["peptide_bond"].append(
                        f"{resn}{num}-{nxt_resn}{nxt_num} {d:.3f}")
            if "CA" in at and "CA" in nxt:
                d = dist(at["CA"], nxt["CA"])
                if not CA_CA[0] <= d <= CA_CA[1]:
                    out["CA_CA"].append(
                        f"{resn}{num}-{nxt_resn}{nxt_num} {d:.3f}")

    # clashes, skipping atoms in the same or adjacent residues, which are bonded
    flat = []
    for i, (num, resn, at) in enumerate(residues):
        for nm, xyz in at.items():
            if not nm.startswith("H"):
                flat.append((i, f"{resn}{num}:{nm}", xyz))
    worst = None
    for a in range(len(flat)):
        for b in range(a + 1, len(flat)):
            if abs(flat[a][0] - flat[b][0]) <= 1:
                continue
            d = dist(flat[a][2], flat[b][2])
            if d < CLASH:
                out["clash"].append(f"{flat[a][1]}/{flat[b][1]} {d:.3f}")
                if worst is None or d < worst:
                    worst = d
    if worst is not None:
        out["_worst_clash"] = [f"{worst:.3f}"]
    return dict(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("roots", nargs="+",
                    help="directories of predictions; each is reported as an arm")
    ap.add_argument("--chain", default="C", help="peptide chain id (default C)")
    ap.add_argument("--baseline", action="store_true",
                    help="print the standard-residue control prominently: the "
                         "violation rate over arms whose peptide contains only "
                         "the 20 standard residues. If that rate is comparable "
                         "to the modified arms, the missing-frame mechanism "
                         "explains nothing and the finding is dead.")
    a = ap.parse_args()

    STD = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
           "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
           "TYR", "VAL"}
    KEYS = ("peptide_bond", "internal_OXT", "CA_CA", "N_CA", "CA_C", "clash")
    agg: dict[str, dict] = {}

    for root in a.roots:
        d = pathlib.Path(root)
        files = sorted(f for f in d.rglob("*.pdb") if "predictions" in str(f))
        if not files:
            files = sorted(d.rglob("*.pdb"))
        if not files:
            print(f"  {root}: no .pdb found")
            continue
        tot = collections.Counter()
        nonstd = set()
        worst = None
        for f in files:
            residues = read_pdb(f, a.chain)
            if not residues:
                continue
            nonstd |= {r for _, r, _ in residues if r not in STD}
            r = audit(residues)
            for k in KEYS:
                if r.get(k):
                    tot[k] += len(r[k])
                    tot[k + "_samples"] += 1
            if r.get("_worst_clash"):
                w = float(r["_worst_clash"][0])
                worst = w if worst is None else min(worst, w)
        agg[d.name] = {"n": len(files), "tot": tot, "nonstd": sorted(nonstd),
                       "worst": worst}

    print(f"peptide chain {a.chain} · peptide bond accepted "
          f"{PEPTIDE_BOND[0]}-{PEPTIDE_BOND[1]} A · clash floor {CLASH} A\n")
    hdr = f"{'arm':<14}{'files':>6}" + "".join(f"{k.split('_')[0][:8]:>10}" for k in KEYS)
    print(hdr + f"{'worst clash':>13}  non-standard")
    for name, v in agg.items():
        row = f"{name:<14}{v['n']:>6}"
        for k in KEYS:
            c = v["tot"].get(k, 0)
            s = v["tot"].get(k + "_samples", 0)
            row += f"{(f'{c}/{s}f' if c else '0'):>10}"
        worst_txt = f"{v['worst']:.2f}" if v["worst"] else "--"
        row += f"{worst_txt:>13}"
        row += "  " + (",".join(v["nonstd"]) if v["nonstd"] else "-- all standard")
        print(row)

    if a.baseline:
        std_arms = {k: v for k, v in agg.items() if not v["nonstd"]}
        mod_arms = {k: v for k, v in agg.items() if v["nonstd"]}

        def rate(arms, key):
            f = sum(v["tot"].get(key + "_samples", 0) for v in arms.values())
            n = sum(v["n"] for v in arms.values())
            return (f, n, (f / n if n else 0.0))

        print("\n" + "=" * 72)
        print(" THE CONTROL: standard-residue arms vs modified-residue arms")
        print("=" * 72)
        print(f" standard arms: {len(std_arms)}   modified arms: {len(mod_arms)}")
        for key in ("peptide_bond", "internal_OXT", "clash"):
            fs, ns, rs = rate(std_arms, key)
            fm, nm, rm = rate(mod_arms, key)
            print(f"  {key:<14} standard {fs}/{ns} files ({rs:6.1%})   "
                  f"modified {fm}/{nm} files ({rm:6.1%})")
        print("\n If the two columns are comparable, the missing-frame mechanism")
        print(" explains nothing and the violation finding does not survive.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
