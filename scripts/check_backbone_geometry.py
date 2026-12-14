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
    """Geometry flag counts, or None when there is no identifiable peptide chain.

    Returning all-zero counts for a structure with no peptide (audit blocker 15,
    2026-12-14) is the same fail-open this script's outer loop already had fixed: a
    structure the script could not read reported FLAWLESS geometry, zero flags on every
    criterion, and the caller had no way to tell that apart from a clean pass. None forces
    the caller to count it as unreadable instead.
    """
    pep = peptide_chain(st)
    out = {"omega": 0, "angle": 0, "caca": 0, "clash": 0}
    if pep is None:
        return None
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


def read_truth(rid, arm_dir):
    """The CRYSTAL structure of a record, in the same shape read_dump gives for a sample, using
    the same atom set (atoms present in the dump). The calibration: a check that flags the
    crystals cannot be read as a statement about predictions."""
    from score_phosbench import Rec

    r = Rec(rid, arm_dir)
    ok, msg = r.order_ok()
    if not ok:
        raise ValueError(f"{rid}: atom order unverified ({msg})")
    st = {}
    for ci, c in enumerate(r.ch):
        if not r.mask[ci] or int(c["mol_type"]) != 0:
            continue
        key = str(ci)
        r0, rn = int(c["res_idx"]), int(c["res_num"])
        for pos in range(rn):
            res = r.res[r0 + pos]
            a0, an = int(res["atom_idx"]), int(res["atom_num"])
            entry = {"name": r.rn[r0 + pos]}
            for j in range(a0, a0 + an):
                if int(r.remap[j]) >= 0 and np.isfinite(r.src_xyz[j]).all():
                    entry[r.an[j]] = np.asarray(r.src_xyz[j], dtype=np.float64)
            st.setdefault(key, {})[pos + 1] = entry
    return st


def main():
    if sys.argv[1] == "--truth":
        ids, arm = sys.argv[2].split(","), sys.argv[3]
        print("CALIBRATION: the same flags on the CRYSTAL structures (should be ~0 if the thresholds are sane)")
        bad = 0
        for rid in ids:
            f = flags(read_truth(rid, arm))
            if f is None:
                print(f"  !! {rid}: no identifiable peptide chain in the CRYSTAL; "
                      f"counted as unreadable, not as a clean pass")
                bad += 1
                continue
            print(f"  {rid}: omega {f['omega']}  angle {f['angle']}  caca {f['caca']}  clash {f['clash']}")
        if bad:
            print(f"!! {bad} of {len(ids)} crystal structures were unreadable; the "
                  f"calibration above does not cover them")
            return 1
        return 0
    ids = sys.argv[1].split(",")
    print(f"{'arm':<12}{'samples':>8}{'omega<150':>11}{'angles':>8}{'CA-CA':>8}{'clash':>8}{'any':>7}")
    rc = 0
    for arm in sys.argv[2:]:
        n = 0
        unreadable = 0
        c = dict(omega=0, angle=0, caca=0, clash=0, any=0)
        for rid in ids:
            got = 0
            for k in range(50):
                try:
                    st = read_dump(rid, arm, k)
                except Exception:
                    continue
                f = flags(st)
                if f is None:
                    unreadable += 1
                    continue
                n += 1
                got += 1
                for key in ("omega", "angle", "caca", "clash"):
                    c[key] += f[key] > 0
                c["any"] += any(f.values())
            # FAIL CLOSED. A record that produced nothing used to contribute nothing,
            # so a missing or unreadable arm printed a row of flawless zeros and exited
            # 0 -- the single worst failure mode in this directory, because this is the
            # check the slurm scripts label INDEPENDENT. An absent subject is now an
            # error, not a clean bill of health.
            if got == 0:
                print(f"!! {arm}: record {rid} produced no readable sample", file=sys.stderr)
                unreadable += 1
                rc = 1
        if n == 0:
            print(f"!! {arm}: NO readable samples at all; refusing to report a rate",
                  file=sys.stderr)
            rc = 1
        print(f"{Path(arm).name:<12}{n:>8}" + "".join(f"{c[k] / max(n, 1):>{w}.0%}" for k, w in (("omega", 11), ("angle", 8), ("caca", 8), ("clash", 8), ("any", 7)))
              + (f"   !! {unreadable} record(s) unreadable" if unreadable else ""))
    return rc


if __name__ == "__main__":
    sys.exit(main() or 0)
