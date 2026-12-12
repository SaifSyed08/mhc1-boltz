#!/usr/bin/env python3
"""Side-chain dihedrals and the OG-P bond check for modified residues.

COMMITTED 2026-12-12 AFTER AN AUDIT CAUGHT ITS ABSENCE. The report
RESULT_p4_two_dihedrals.md claimed "the chi1/chi2 code is ~20 lines of dihedral
arithmetic in this report's commit". It was not: that commit contained the
report and nothing else, so the result was unreproducible from the repo. Stating
that code is committed when it is not is worse than omitting it, because it
tells a reader the check has been done.

READ bond_og_p BEFORE QUOTING chi2. A torsion CA-CB-OG-P is meaningless unless
OG-P is an actual bond. Parent typing detaches the phosphate entirely -- OG-P
goes 1.54 -> 3.97 A in 20/20 structures -- so the "chi2" it appears to change is
a pseudo-torsion through a non-bond, which is exactly the error the audit found.
chi2_if_bonded() returns None rather than a number when the bond is broken, so
the mistake cannot be repeated silently.
"""
import math
import numpy as np

BOND_MAX = 2.0   # A; a real C-O-P ester is ~1.60


def dihedral(p0, p1, p2, p3) -> float:
    """Signed dihedral in degrees. Validated against gemmi.calculate_dihedral
    to 3e-14 deg over 5000 random quadruples, and against Ramachandran sanity
    (alpha-helix phi ~ -60). An earlier version of this had the sign inverted;
    the helix check is what caught it, so keep the check."""
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, n) * n
    w = b2 - np.dot(b2, n) * n
    return float(np.degrees(np.arctan2(np.dot(np.cross(n, v), w), np.dot(v, w))))


def atoms(res) -> dict:
    return {a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in res}


def bond_og_p(res):
    """OG-P distance, or None if either atom is absent. The gate on chi2."""
    g = atoms(res)
    if "OG" not in g or "P" not in g:
        return None
    return float(np.linalg.norm(g["OG"] - g["P"]))


def chi1(res, gamma="OG"):
    g = atoms(res)
    if not all(k in g for k in ("N", "CA", "CB", gamma)):
        return None
    return dihedral(g["N"], g["CA"], g["CB"], g[gamma])


def chi2_if_bonded(res):
    """CA-CB-OG-P, but ONLY when OG-P is a real bond. Returns
    (chi2, og_p) with chi2=None when the phosphate is detached."""
    d = bond_og_p(res)
    if d is None:
        return None, None
    g = atoms(res)
    if d > BOND_MAX:
        return None, d          # detached: a torsion here is meaningless
    if not all(k in g for k in ("CA", "CB", "OG", "P")):
        return None, d
    return dihedral(g["CA"], g["CB"], g["OG"], g["P"]), d


def chi1_sweep(res, degrees: float):
    """How far a chi1 rotation of `degrees` can actually move P.

    The lever arm is P's PERPENDICULAR distance from the CA-CB axis, which for
    phosphoserine is only ~1.56 A because OG-P points back along the axis. A
    37 deg rotation therefore sweeps ~0.99 A, not the ~3 A the retracted report
    asserted. Always compute the chord; never eyeball it from the angle."""
    g = atoms(res)
    if not all(k in g for k in ("CA", "CB", "P")):
        return None
    ax = (g["CB"] - g["CA"]) / np.linalg.norm(g["CB"] - g["CA"])
    v = g["P"] - g["CA"]
    r = float(np.linalg.norm(v - np.dot(v, ax) * ax))
    return 2 * r * math.sin(math.radians(abs(degrees)) / 2), r


def circ(vals):
    """Circular mean and Mardia sd, plus R. CHECK R BEFORE QUOTING THE MEAN:
    multimodal rotamer populations give a circular mean that no sample
    occupies. P6 chi1 has R=0.41 across three wells and its '+39.3 deg mean'
    is a mixture artefact; P4 has R=0.97 and is trustworthy."""
    r = np.radians(vals)
    R = np.mean(np.exp(1j * r))
    mag = abs(R)
    return (float(np.degrees(np.angle(R))),
            float(np.degrees(math.sqrt(max(0.0, -2 * math.log(max(1e-12, mag)))))),
            float(mag))
