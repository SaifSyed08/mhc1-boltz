#!/usr/bin/env python3
"""Truth-free interface features for reranking peptide-MHC predictions.

MOTIVATION. reports/RESULT_rerank_downside.md establishes that taking the
model's own top-ranked sample instead of the pool mean costs more than it gains:
median downside 1.137 A against median upside 0.617 A, unfavourable on 88 of 99
records, a ratio of 2.16x, worst case 11.95 A. It also establishes that the
model cannot see this. Within-record Spearman against peptide RMSD is +0.072 for
groove_rmsd and -0.084 for lddt_intra. The groove looks the same whether the
peptide is 3 A out or 12 A out, which is the first real argument for scoring the
interface with something the model did not produce.

Every feature here is computable from a single predicted structure with no
reference, so it can run at inference time on a real target.

FEATURES.
  bsa              buried surface area of the complex, A^2:
                     SASA(peptide alone) + SASA(receptor alone) - SASA(complex)
  pep_buried_frac  fraction of the peptide's own surface that is buried
  n_contact_4      peptide-receptor heavy-atom pairs within 4.0 A
  n_contact_5      the same within 5.0 A
  coulomb          screened Coulomb between peptide and receptor, see below
  lj               Lennard-Jones 6-12 with generic radii, see below

A misplaced peptide should bury less of itself and make fewer contacts, so bsa
and pep_buried_frac are the direct test of the hypothesis that a peptide out of
the groove is detectable without knowing where it belongs.

HONEST LIMITS ON THE ENERGY TERMS. `coulomb` and `lj` are NOT a force field and
must not be reported as energies in kcal/mol. Charges are assigned by formal
group (Arg/Lys/His sidechain +1, Asp/Glu -1, phosphate -2 spread over its
oxygens, termini ignored) and radii are generic per element. A distance-
dependent dielectric is used as a crude screen. They are monotone proxies for
"are the charged groups near things of opposite sign", nothing more. If they
turn out to carry signal, the next step is a real force field, not a better
version of this. They are included because the cheapest version of a hypothesis
is worth running before the expensive one.

VALIDATION IS SEPARATE FROM SCORING. This script only computes features. To
test whether they detect anything you need several samples per record AND their
true RMSDs, and the correlation that matters is WITHIN record, not across
records: across records the features track peptide length and composition, which
tells you nothing about choosing among samples of one target. Pass --truth to
emit the reference RMSD alongside, for that analysis only.

Usage:
  interface_score.py STRUCTURE [STRUCTURE ...] [--peptide-chain C] [--json out]
  interface_score.py --pool DIR            # every sample*.cif under DIR
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import sys

import freesasa
import gemmi
import numpy as np

# Generic element radii, A. Same convention as scripts/pser_sasa.py so the two
# analyses stay comparable.
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
         "SE": 1.90, "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98,
         "MG": 1.73, "ZN": 1.39, "NA": 2.27, "K": 2.75, "CA": 2.31}
DEFAULT_RADIUS = 1.70

# Formal charges by (residue, atom). Deliberately coarse; see the docstring.
POS_SIDECHAIN = {"ARG": ["NH1", "NH2", "NE"], "LYS": ["NZ"],
                 "HIS": ["ND1", "NE2"]}
NEG_SIDECHAIN = {"ASP": ["OD1", "OD2"], "GLU": ["OE1", "OE2"]}
PHOSPHATE_ATOMS = ["O1P", "O2P", "O3P", "OP1", "OP2", "OP3"]
PHOSPHO_RES = {"SEP", "TPO", "PTR"}


def element_of(atom) -> str:
    try:
        return atom.element.name.upper()
    except Exception:
        return "C"


def radius_of(atom) -> float:
    return RADII.get(element_of(atom), DEFAULT_RADIUS)


def is_hydrogen(atom) -> bool:
    return element_of(atom) == "H"


def formal_charge(res_name: str, atom_name: str) -> float:
    """Coarse formal charge. Not a force field; see the module docstring."""
    rn, an = res_name.upper(), atom_name.upper()
    if rn in PHOSPHO_RES and an in PHOSPHATE_ATOMS:
        return -2.0 / 3.0            # -2 spread over the three oxygens
    for r, atoms in POS_SIDECHAIN.items():
        if rn == r and an in atoms:
            return +1.0 / len(atoms)
    for r, atoms in NEG_SIDECHAIN.items():
        if rn == r and an in atoms:
            return -1.0 / len(atoms)
    return 0.0


def collect(struct_path: pathlib.Path, peptide_chain: str | None):
    """Return (peptide_atoms, receptor_atoms) as lists of dicts.

    The peptide is identified as the SHORTEST polymer chain unless named, which
    is correct for peptide-MHC: the peptide is 8-11 residues against a 275-276
    residue heavy chain and a 99-100 residue b2m.
    """
    st = gemmi.read_structure(str(struct_path))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    if len(st) == 0:
        raise ValueError(f"{struct_path}: no model")
    model = st[0]

    chains = [(ch.name, len(ch)) for ch in model]
    if not chains:
        raise ValueError(f"{struct_path}: no chains")
    if peptide_chain is not None:
        pep_name = peptide_chain
        if pep_name not in [c for c, _ in chains]:
            raise ValueError(f"{struct_path}: no chain {pep_name}; "
                             f"have {[c for c, _ in chains]}")
    else:
        pep_name = min(chains, key=lambda cn: cn[1])[0]

    pep, rec = [], []
    for ch in model:
        bucket = pep if ch.name == pep_name else rec
        for res in ch:
            for atom in res:
                if is_hydrogen(atom):
                    continue
                bucket.append({
                    "xyz": (atom.pos.x, atom.pos.y, atom.pos.z),
                    "r": radius_of(atom),
                    "q": formal_charge(res.name, atom.name),
                })
    if not pep or not rec:
        raise ValueError(f"{struct_path}: peptide {len(pep)} / receptor "
                         f"{len(rec)} atoms; chains {chains}")
    return pep, rec, pep_name, chains


def sasa(atoms, probe: float = 1.4):
    """Return (total area, per-atom areas) for a list of atoms."""
    coords, radii = [], []
    for a in atoms:
        coords.extend(a["xyz"])
        radii.append(a["r"])
    params = freesasa.Parameters({"probe-radius": probe,
                                  "algorithm": freesasa.LeeRichards})
    res = freesasa.calcCoord(coords, radii, params)
    per_atom = [res.atomArea(i) for i in range(len(radii))]
    return res.totalArea(), per_atom


def score(struct_path: pathlib.Path, peptide_chain: str | None) -> dict:
    pep, rec, pep_name, chains = collect(struct_path, peptide_chain)

    s_pep, _ = sasa(pep)
    s_rec, _ = sasa(rec)
    # The peptide is built FIRST in the complex, so the first len(pep) per-atom
    # areas are its own. Summing them is the only correct way to get the
    # peptide's SASA in the complex: s_cplx - s_rec is NOT that number, because
    # the receptor's own exposure also changes on binding, and using it gives
    # buried fractions above 1.
    s_cplx, per_atom = sasa(pep + rec)
    s_pep_in_cplx = float(sum(per_atom[:len(pep)]))
    bsa = s_pep + s_rec - s_cplx

    P = np.array([a["xyz"] for a in pep], dtype=float)
    R = np.array([a["xyz"] for a in rec], dtype=float)
    qP = np.array([a["q"] for a in pep], dtype=float)
    qR = np.array([a["q"] for a in rec], dtype=float)
    rP = np.array([a["r"] for a in pep], dtype=float)
    rR = np.array([a["r"] for a in rec], dtype=float)

    # Pairwise distances, chunked so a 10k-atom receptor stays in memory.
    n_c4 = n_c5 = 0
    coulomb = 0.0
    lj = 0.0
    CHUNK = 512
    for i in range(0, len(P), CHUNK):
        d = np.linalg.norm(P[i:i + CHUNK, None, :] - R[None, :, :], axis=-1)
        np.clip(d, 0.5, None, out=d)
        n_c4 += int((d < 4.0).sum())
        n_c5 += int((d < 5.0).sum())

        # Distance-dependent dielectric, eps = 4r, as a crude screen. Cut at
        # 12 A so the sum is local rather than dominated by distant charges.
        qq = qP[i:i + CHUNK, None] * qR[None, :]
        mask = (d < 12.0) & (qq != 0.0)
        if mask.any():
            coulomb += float(np.sum(332.0 * qq[mask] / (4.0 * d[mask] ** 2)))

        # LJ 6-12 with sigma from summed radii, uniform epsilon. Cut at 8 A.
        sig = (rP[i:i + CHUNK, None] + rR[None, :]) * 0.5
        m2 = d < 8.0
        if m2.any():
            sr = sig[m2] / d[m2]
            lj += float(np.sum(0.1 * (sr ** 12 - 2.0 * sr ** 6)))

    return {
        "path": str(struct_path),
        "peptide_chain": pep_name,
        "chains": {c: n for c, n in chains},
        "n_pep_atoms": len(pep),
        "n_rec_atoms": len(rec),
        "sasa_pep_alone": round(s_pep, 2),
        "sasa_pep_in_complex": round(s_pep_in_cplx, 2),
        "sasa_complex": round(s_cplx, 2),
        "bsa": round(bsa, 2),
        "pep_buried_frac": round(1.0 - s_pep_in_cplx / s_pep, 4)
        if s_pep > 0 else None,
        "n_contact_4": n_c4,
        "n_contact_5": n_c5,
        "coulomb": round(coulomb, 3),
        "lj": round(lj, 3),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("structures", nargs="*", type=pathlib.Path)
    ap.add_argument("--pool", type=pathlib.Path,
                    help="score every sample*.cif under this directory tree")
    ap.add_argument("--peptide-chain", default=None,
                    help="chain id of the peptide; default is the shortest chain")
    ap.add_argument("--json", type=pathlib.Path, help="write results as JSON")
    args = ap.parse_args()

    paths = list(args.structures)
    if args.pool is not None:
        paths.extend(sorted(args.pool.rglob("sample*.cif")))
    if not paths:
        ap.error("no structures given")

    rows, failed = [], []
    for p in paths:
        try:
            rows.append(score(p, args.peptide_chain))
        except Exception as e:                      # noqa: BLE001
            failed.append((str(p), f"{type(e).__name__}: {e}"))

    hdr = f"{'structure':<46} {'bsa':>9} {'buried':>7} {'c4':>5} {'c5':>6} {'coul':>9} {'lj':>9}"
    print(hdr)
    print("-" * len(hdr))
    for r in rows:
        name = pathlib.Path(r["path"]).parts[-2:] if len(
            pathlib.Path(r["path"]).parts) > 1 else (r["path"],)
        label = "/".join(name)
        bf = r["pep_buried_frac"]
        print(f"{label:<46} {r['bsa']:>9.1f} "
              f"{(f'{bf:.3f}' if bf is not None else '--'):>7} "
              f"{r['n_contact_4']:>5} {r['n_contact_5']:>6} "
              f"{r['coulomb']:>9.1f} {r['lj']:>9.1f}")

    if failed:
        print(f"\n{len(failed)} structure(s) failed:")
        for p, e in failed[:10]:
            print(f"  {p}: {e}")

    if args.json:
        args.json.write_text(json.dumps(rows, indent=2))
        print(f"\nwrote {args.json} ({len(rows)} rows)")

    print("\nNOTE: coulomb and lj are coarse proxies, NOT energies in kcal/mol.")
    print("Detectability must be measured WITHIN record, across samples of one")
    print("target. Across-record correlation tracks peptide length and tells")
    print("you nothing about choosing among samples.")
    return 1 if failed and not rows else 0


if __name__ == "__main__":
    raise SystemExit(main())
