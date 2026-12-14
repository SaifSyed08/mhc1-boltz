#!/usr/bin/env python3
"""Side-chain torsions at the modified residue -- the check the bond/angle projection CANNOT pass
by construction.

WHY. The residue projection pins 1-2 and 1-3 distances, so any check of a bond length or a bond
angle passes because it was set, not because the structure is right. Torsions are deliberately
left free, so they are independent evidence about what the projection did:

  * if the projection were quietly pulling side chains towards the input reference conformer,
    chi1 would collapse towards one value -- the circular spread would shrink;
  * if guidance were wrecking the side chain in a way bands merely paper over, chi1 would sit
    away from the three staggered wells that real rotamers occupy.

Reports, per arm, over the modified residues (those carrying a phosphate P):
  n            samples with a measurable chi1
  mean/spread  circular mean and circular standard deviation of chi1, in degrees
  staggered    share within 30 deg of -60, +60 or 180 (the rotamer wells)
  chi2         the same spread for CA-CB-OG-P
Crystals are printed first as the yardstick; they are never a target.

    python3 scripts/check_sidechain_torsions.py <ids,comma> <arm_dir> [<arm_dir> ...]
    python3 scripts/check_sidechain_torsions.py --truth <ids,comma> <any_arm_dir>
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_backbone_geometry import read_truth  # noqa: E402
from check_chem_validity import read_dump  # noqa: E402

OXY = ("OG", "OG1", "OH")


def torsion(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    n = np.linalg.norm(b1)
    if n < 1e-8:
        return np.nan
    b1n = b1 / n
    v, w = b0 - (b0 @ b1n) * b1n, b2 - (b2 @ b1n) * b1n
    if np.linalg.norm(v) < 1e-8 or np.linalg.norm(w) < 1e-8:
        return np.nan
    return np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w))


def chis(st):
    out = []
    for ch, rs in st.items():
        for rn, at in rs.items():
            if "P" not in at:
                continue
            ox = next((o for o in OXY if o in at), None)
            if ox is None or not all(k in at for k in ("N", "CA", "CB")):
                continue
            c1 = torsion(at["N"], at["CA"], at["CB"], at[ox])
            c2 = torsion(at["CA"], at["CB"], at[ox], at["P"])
            out.append((c1, c2))
    return out


def circ(v):
    v = np.asarray([x for x in v if np.isfinite(x)], dtype=float)
    if v.size == 0:
        return np.nan, np.nan
    r = np.radians(v)
    C, S = np.cos(r).mean(), np.sin(r).mean()
    R = np.hypot(C, S)
    mean = np.degrees(np.arctan2(S, C))
    sd = np.degrees(np.sqrt(-2.0 * np.log(max(R, 1e-12))))
    return mean, sd


def staggered(v):
    v = np.asarray([x for x in v if np.isfinite(x)], dtype=float)
    if v.size == 0:
        return np.nan
    d = np.minimum.reduce([np.abs(((v - w + 180) % 360) - 180) for w in (-60.0, 60.0, 180.0)])
    return float((d <= 30.0).mean())


def report(label, rows):
    c1 = [a for a, _ in rows]
    c2 = [b for _, b in rows]
    m1, s1 = circ(c1)
    _m2, s2 = circ(c2)
    print(f"{label:<14}{len(c1):>6}{m1:>10.1f}{s1:>10.1f}{staggered(c1):>11.0%}{s2:>10.1f}{staggered(c2):>10.0%}")


def main():
    truth = sys.argv[1] == "--truth"
    ids = sys.argv[2 if truth else 1].split(",")
    arms = sys.argv[3:] if truth else sys.argv[2:]
    print(f"{'arm':<14}{'n':>6}{'chi1 mean':>10}{'chi1 sd':>10}{'staggered':>11}{'chi2 sd':>10}{'stagg2':>10}")
    if truth:
        rows = []
        for rid in ids:
            rows += chis(read_truth(rid, arms[0]))
        report("CRYSTALS", rows)
        return
    for arm in arms:
        rows = []
        for rid in ids:
            for k in range(50):
                try:
                    rows += chis(read_dump(rid, arm, k))
                except IndexError:
                    break
                except Exception:
                    continue
        report(Path(arm).name, rows)


if __name__ == "__main__":
    main()
