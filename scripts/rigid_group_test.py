#!/usr/bin/env python3
"""Is a modified residue's "perfect" internal geometry an achievement, or a pasted conformer?

THE CLAIM THIS EXISTS TO KILL OR KEEP. On 2026-12-11 I measured Boltz-1's
phosphate groups and found every P-O bond in 1.465-1.593 A and every O-P-O angle
in 104.9-113.3 deg -- near-ideal -- and wrote that the model "builds a chemically
correct phosphate and then fails to place it". That sentence has an obvious kill
shot: *so what, you handed it the bond lengths.* A non-standard residue enters
Boltz as per-atom tokens built from its CCD reference conformer
(`tokenize/boltz.py`, `featurizer.py`), so its internal geometry could be correct
BY CONSTRUCTION and tell us nothing about what the model learned.

This decides it, on structures already on disk, with no GPU.

THE DISCRIMINATING MEASUREMENT is variance, not accuracy. Accuracy against an
ideal cannot separate "the model got it right" from "the model copied it",
because both land on the ideal. Variance can:

  * If the phosphate's INTERNAL coordinates (P-O lengths, O-P-O angles) have
    near-zero sample-to-sample spread while its PLACEMENT coordinates (chi1,
    chi2) swing freely, the group is a rigid body that is being positioned
    badly, not a chemistry the model understands. "Perfect geometry" is then a
    property of the CCD entry, not of the prediction.
  * If internal coordinates vary across samples the way placement does, the
    model really is building the group each time and the original claim stands.

THE CONTROL THAT DECIDES WHETHER THE PHOSPHATE IS SPECIAL AT ALL. ASP's
carboxylate (asp4 arm) is a charged, chemically similar side-chain group on a
STANDARD residue, built through the standard-residue path rather than the
per-atom CCD path. If ASP's carboxylate is equally rigid, then "ideal internal
geometry" is simply what every residue gets and says nothing about phosphates --
which would make the original headline not merely narrow but empty. A standard
residue's backbone bonds in the same files give a second floor.

Reports SD, not just range: a range grows with n and cannot be compared across
groups with different sample counts. (The within-arm range yardstick elsewhere
in this project has exactly that defect; see RESULT_p6_burial_predicted_engines.)
"""

from __future__ import annotations

import argparse
import collections
import glob
import math
import pathlib
import statistics


# group -> (residue names, internal measurements, placement torsions)
# Internal: bonds as 2-tuples, angles as 3-tuples. Placement: 4-tuples.
GROUPS = {
    "SEP_phosphate": {
        "resnames": ("SEP",),
        "bonds": [("P", "OG"), ("P", "O1P"), ("P", "O2P"), ("P", "O3P")],
        "angles": [("OG", "P", "O1P"), ("OG", "P", "O2P"), ("OG", "P", "O3P"),
                   ("O1P", "P", "O2P"), ("O1P", "P", "O3P"), ("O2P", "P", "O3P")],
        "torsions": [("N", "CA", "CB", "OG"), ("CA", "CB", "OG", "P")],
    },
    "TPO_phosphate": {
        "resnames": ("TPO",),
        "bonds": [("P", "OG1"), ("P", "O1P"), ("P", "O2P"), ("P", "O3P")],
        "angles": [("OG1", "P", "O1P"), ("O1P", "P", "O2P"), ("O2P", "P", "O3P")],
        "torsions": [("N", "CA", "CB", "OG1"), ("CA", "CB", "OG1", "P")],
    },
    "ASP_carboxylate": {
        "resnames": ("ASP",),
        "bonds": [("CB", "CG"), ("CG", "OD1"), ("CG", "OD2")],
        "angles": [("OD1", "CG", "OD2"), ("CB", "CG", "OD1"), ("CB", "CG", "OD2")],
        "torsions": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    },
    "GLU_carboxylate": {
        "resnames": ("GLU",),
        "bonds": [("CG", "CD"), ("CD", "OE1"), ("CD", "OE2")],
        "angles": [("OE1", "CD", "OE2"), ("CG", "CD", "OE1")],
        "torsions": [("N", "CA", "CB", "CG"), ("CB", "CG", "CD", "OE1")],
    },
    # Floor: a standard residue's own backbone, built by the standard path.
    "PHE_backbone_floor": {
        "resnames": ("PHE",),
        "bonds": [("N", "CA"), ("CA", "C"), ("C", "O")],
        "angles": [("N", "CA", "C")],
        "torsions": [("N", "CA", "CB", "CG")],
    },
    # THE MATCHED CONTROL. ARG and SER are standard residues in the SAME peptide
    # chain as the SEP (scaffold RRFSRSPIRR), so they share the peptide's
    # flexibility and differ from SEP only in how they are tokenized: framed
    # standard residue vs unframed per-atom CCD tokens. Any internal-variance
    # gap that survives THIS comparison is about tokenization, not about being
    # in a floppy chain.
    "ARG_sidechain_matched": {
        "resnames": ("ARG",),
        "bonds": [("CD", "NE"), ("NE", "CZ"), ("CZ", "NH1"), ("CZ", "NH2")],
        "angles": [("NH1", "CZ", "NH2"), ("NE", "CZ", "NH1"), ("CD", "NE", "CZ")],
        "torsions": [("N", "CA", "CB", "CG"), ("CG", "CD", "NE", "CZ")],
    },
    "SER_sidechain_matched": {
        "resnames": ("SER",),
        "bonds": [("CA", "CB"), ("CB", "OG")],
        "angles": [("CA", "CB", "OG"), ("N", "CA", "CB")],
        "torsions": [("N", "CA", "CB", "OG")],
    },
}


def dist(a, b):
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))


def angle(a, b, c):
    u = [p - q for p, q in zip(a, b)]
    v = [p - q for p, q in zip(c, b)]
    nu = math.sqrt(sum(x * x for x in u))
    nv = math.sqrt(sum(x * x for x in v))
    if nu == 0 or nv == 0:
        return None
    cos = sum(x * y for x, y in zip(u, v)) / (nu * nv)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def torsion(a, b, c, d):
    """Proper dihedral a-b-c-d in degrees, -180..180."""
    b0 = [x - y for x, y in zip(a, b)]
    b1 = [x - y for x, y in zip(c, b)]
    b2 = [x - y for x, y in zip(d, c)]
    n1 = math.sqrt(sum(x * x for x in b1))
    if n1 == 0:
        return None
    b1 = [x / n1 for x in b1]
    v = [x - sum(p * q for p, q in zip(b0, b1)) * y for x, y in zip(b0, b1)]
    w = [x - sum(p * q for p, q in zip(b2, b1)) * y for x, y in zip(b2, b1)]
    x = sum(p * q for p, q in zip(v, w))
    cr = [b1[1] * v[2] - b1[2] * v[1],
          b1[2] * v[0] - b1[0] * v[2],
          b1[0] * v[1] - b1[1] * v[0]]
    y = sum(p * q for p, q in zip(cr, w))
    if x == 0 and y == 0:
        return None
    return math.degrees(math.atan2(y, x))


def read_pdb_residues(path: pathlib.Path):
    """[(chain, resnum, resname, {atom: xyz})] for every residue in the file."""
    cur, out = None, []
    for line in path.open():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        ch = line[21]
        num = int(line[22:26])
        name = line[17:20].strip()
        key = (ch, num, name)
        if cur is None or cur[0] != key:
            cur = (key, {})
            out.append(cur)
        cur[1][line[12:16].strip()] = (float(line[30:38]), float(line[38:46]),
                                       float(line[46:54]))
    return [(k[0], k[1], k[2], at) for k, at in out]


def circular_sd(degs):
    """SD of angles on a circle, so a torsion straddling +-180 is not reported
    as enormous scatter when it is in fact tight."""
    if len(degs) < 2:
        return float("nan")
    s = sum(math.sin(math.radians(d)) for d in degs) / len(degs)
    c = sum(math.cos(math.radians(d)) for d in degs) / len(degs)
    r = math.sqrt(s * s + c * c)
    if r >= 1.0:
        return 0.0
    if r <= 1e-12:
        return float("inf")
    return math.degrees(math.sqrt(-2.0 * math.log(r)))


def collect(files, spec, peptide_only=False):
    """measurement label -> list of values, one per (file, residue).

    peptide_only restricts to the SHORTEST chain. This is not a convenience: the
    modified residue always sits in the peptide, while ASP/GLU/PHE occur mostly
    in the ordered MHC, so comparing them across the whole file confounds
    "frame-free tokenization" with "flexible peptide vs ordered protein". The
    matched control is a STANDARD residue in the SAME chain as the SEP.
    """
    vals = collections.defaultdict(list)
    nres = 0
    for f in files:
        residues = read_pdb_residues(f)
        if peptide_only:
            counts = collections.Counter(ch for ch, _n, _nm, _at in residues)
            pep = min(counts, key=lambda c: counts[c])
            residues = [r for r in residues if r[0] == pep]
        for _ch, num, name, at in residues:
            if name not in spec["resnames"]:
                continue
            nres += 1
            for pair in spec["bonds"]:
                if all(x in at for x in pair):
                    vals[f"bond {'-'.join(pair)}"].append(dist(at[pair[0]], at[pair[1]]))
            for tri in spec["angles"]:
                if all(x in at for x in tri):
                    v = angle(*(at[x] for x in tri))
                    if v is not None:
                        vals[f"angle {'-'.join(tri)}"].append(v)
            for quad in spec["torsions"]:
                if all(x in at for x in quad):
                    v = torsion(*(at[x] for x in quad))
                    if v is not None:
                        vals[f"TORSION {'-'.join(quad)}"].append(v)
    return vals, nres


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/chem_intervention_n20")
    ap.add_argument("--ckpt", default="pre")
    ap.add_argument("--arms", nargs="+",
                    default=["sep4_sep6", "sep4", "tpo4", "asp4", "glu4", "none"])
    ap.add_argument("--peptide-only", action="store_true",
                    help="restrict to the shortest chain, so the SEP and its "
                         "standard-residue controls share one environment")
    a = ap.parse_args()

    print("RIGID-GROUP TEST: is 'ideal internal geometry' learned, or copied from the CCD?")
    print("Internal coordinates with near-zero SD + placement torsions with large SD")
    print("=> a rigid body being positioned, not a chemistry being built.")
    print("Bond SD in A, angle and TORSION SD in degrees (torsions circular).")
    print()

    for arm in a.arms:
        files = [pathlib.Path(p) for p in sorted(glob.glob(
            f"{a.root}/{a.ckpt}/{arm}/boltz_results_*/predictions/*/*.pdb"))]
        if not files:
            continue
        print(f"=== {a.ckpt}/{arm}: {len(files)} samples ===")
        for gname, spec in GROUPS.items():
            vals, nres = collect(files, spec, peptide_only=a.peptide_only)
            if not vals:
                continue
            internal, placement = [], []
            lines = []
            for label in sorted(vals):
                v = vals[label]
                if len(v) < 2:
                    continue
                if label.startswith("TORSION"):
                    sd = circular_sd(v)
                    placement.append(sd)
                    lines.append(f"      {label:34s} n={len(v):3d} "
                                 f"mean {statistics.mean(v):8.2f}  SD {sd:8.2f}")
                else:
                    sd = statistics.stdev(v)
                    internal.append(sd)
                    lines.append(f"      {label:34s} n={len(v):3d} "
                                 f"mean {statistics.mean(v):8.3f}  SD {sd:8.4f}")
            print(f"   {gname}  ({nres} residues scored)")
            for ln in lines:
                print(ln)
            if internal and placement:
                mi = statistics.mean(internal)
                mp = statistics.mean(placement)
                print(f"      -> mean INTERNAL SD {mi:.4f} | mean PLACEMENT SD "
                      f"{mp:.2f} deg")
            print()
    print("Read it this way: compare SEP_phosphate's internal SD against")
    print("ASP_carboxylate's and PHE_backbone_floor's in the SAME files. If they")
    print("are all tiny, 'ideal internal geometry' is what every residue gets and")
    print("says nothing specific about phosphates -- the original headline is then")
    print("not just narrow but empty, and the real finding is the placement spread.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
