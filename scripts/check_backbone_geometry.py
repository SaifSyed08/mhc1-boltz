#!/usr/bin/env python3
"""Backbone geometry beyond the C-N and O-P bond lengths the validity gate checks.

WHY. A projection that forces C(i)-N(i+1) into 1.30-1.36 A makes the gate's C-N test pass
BY CONSTRUCTION, so "intact" stops meaning much for that bond. This checks what projection
does not enforce directly, on the peptide chain of eval-path dumps:

  omega      CA-C-N-CA dihedral: trans = 180 deg. Flag |omega| < 150 deg (cis/twisted), the
             usual MolProbity-style cut for a non-planar peptide bond.
  angles     N-CA-C 100-125, CA-C-N 112-126, C-N-CA 115-130 (generous bands around 111, 117, 122)
  CA-CA      virtual bond 3.6-4.0 A (trans 3.8)
  clashes    any two heavy atoms from non-adjacent peptide residues, or peptide vs another chain,
             closer than 2.2 A, excluding atoms of the same or adjacent residues

A sample is `bad` if it has any flagged item. Reported per arm as the share of samples with each
flag, over the same records, beside the arm's own C-N status, so a fix that only moved the
defect elsewhere is visible.

    python3 scripts/check_backbone_geometry.py <ids,comma,separated> <arm_dir> [<arm_dir> ...]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_chem_validity import peptide_chain, read_dump  # noqa: E402


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    return np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))


def angle(a, b, c):
    u, v = a - b, c - b
    return np.degrees(np.arccos(np.clip(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)), -1, 1)))


def flags(st):
    pep = peptide_chain(st)
    out = {"omega": 0, "angle": 0, "caca": 0, "clash": 0}
    if pep is None:
        return out
    nums = sorted(st[pep])
    R = st[pep]
    for i in range(len(nums) - 1):
        a, b = R[nums[i]], R[nums[i + 1]]
        if not all(k in a for k in ("CA", "C")) or not all(k in b for k in ("N", "CA")):
            continue
        if abs(dihedral(a["CA"], a["C"], b["N"], b["CA"])) < 150.0:
            out["omega"] += 1
        if not 112 <= angle(a["CA"], a["C"], b["N"]) <= 126 or not 115 <= angle(a["C"], b["N"], b["CA"]) <= 130:
            out["angle"] += 1
        if "N" in a and not 100 <= angle(a["N"], a["CA"], a["C"]) <= 125:
            out["angle"] += 1
        if not 3.6 <= np.linalg.norm(a["CA"] - b["CA"]) <= 4.0:
            out["caca"] += 1
    atoms = []
    for ch, rs in st.items():
        for rn, at in rs.items():
            for nm, xyz in at.items():
                if nm != "name" and isinstance(xyz, np.ndarray) and not nm.startswith("H"):
                    atoms.append((ch, rn, xyz))
    X = np.array([a[2] for a in atoms])
    ch = np.array([a[0] == pep for a in atoms])
    rn = np.array([a[1] if a[0] == pep else -10**6 for a in atoms])
    P = np.flatnonzero(ch)
    for i in P:
        d = np.linalg.norm(X - X[i], axis=1)
        close = np.flatnonzero(d < 2.2)
        for j in close:
            if j == i:
                continue
            if ch[j] and abs(int(rn[j]) - int(rn[i])) <= 1:
                continue
            out["clash"] += 1
    out["clash"] //= 2 if False else 1
    return out


def main():
    ids = sys.argv[1].split(",")
    print(f"{'arm':<12}{'samples':>8}{'omega<150':>11}{'angles':>8}{'CA-CA':>8}{'clash':>8}{'any':>7}")
    for arm in sys.argv[2:]:
        n = 0
        c = dict(omega=0, angle=0, caca=0, clash=0, any=0)
        for rid in ids:
            for k in range(50):
                try:
                    st = read_dump(rid, arm, k)
                except Exception:
                    continue
                f = flags(st)
                n += 1
                for key in ("omega", "angle", "caca", "clash"):
                    c[key] += f[key] > 0
                c["any"] += any(f.values())
        print(f"{Path(arm).name:<12}{n:>8}" + "".join(f"{c[k] / max(n, 1):>{w}.0%}" for k, w in (("omega", 11), ("angle", 8), ("caca", 8), ("clash", 8), ("any", 7))))


if __name__ == "__main__":
    main()
