#!/usr/bin/env python3
"""Shared structure reading and groove-framed peptide RMSD.

WHY THIS FILE EXISTS. The superposition frame has silently produced two wrong
conclusions in this project. `src/peptide_rmsd.py` sets GROOVE_RESIDUES = 180
(alpha1 + alpha2, the peptide-binding platform) and logs
`groove_start=0 n_groove_ca=180 hc_len=275`. But `scripts/chem_intervention_
analyze.py` had a function NAMED `groove_pep_rmsd` that superposed on every
shared MHC CA -- all 275 -- so its numbers were in a different frame from
everything else in the repo while carrying a name that said otherwise. The two
frames differ by up to 0.3 A, which is larger than most effects here, and a
"correction" I made to RESULT_epr_family.md section 4 was wrong for exactly this
reason: it held at 275 CA and reversed at 180.

So the frame is now a REQUIRED, NAMED argument and every caller states it. There
is no default that lets a caller forget.

Readers for both formats, because Boltz writes PDB and Protenix/Mol-1 write
mmCIF. Both select CA by ATOM NAME, never by index or atom order. That is the
only correct route for modified residues: SEP/TPO/PTR are non-standard, and in
Boltz's own featurizer `atom_center` for SEP points at N rather than CA, so
anything positional measures the wrong atom on precisely the records these
experiments are about.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

GROOVE_180 = 180   # alpha1 + alpha2. The frame the rest of the repo uses.
HEAVY_CHAIN = 275  # full heavy chain, for when a comparison needs it stated.


def read_ca_pdb(path: Path) -> dict[str, dict[int, np.ndarray]]:
    """chain -> {residue number -> CA coord}, from fixed-column PDB."""
    out: dict[str, dict[int, np.ndarray]] = {}
    for line in Path(path).read_text().splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if line[12:16].strip() != "CA":
            continue
        if line[16] not in (" ", "A"):
            continue          # one altloc only, else a residue is counted twice
        out.setdefault(line[21], {})[int(line[22:26])] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return out


def read_ca_cif(path: Path) -> dict[str, dict[int, np.ndarray]]:
    """chain -> {residue number -> CA coord}, from mmCIF.

    Column positions are taken from the atom_site loop header rather than
    assumed, because mmCIF is token-delimited and column ORDER varies between
    writers -- Protenix, Boltz and the PDB do not agree. Chain id prefers
    auth_asym_id when present so that ids match a deposited reference.
    """
    text = Path(path).read_text().splitlines()
    out: dict[str, dict[int, np.ndarray]] = {}
    i = 0
    while i < len(text):
        if text[i].strip() != "loop_":
            i += 1
            continue
        j, cols = i + 1, []
        while j < len(text) and text[j].lstrip().startswith("_"):
            cols.append(text[j].strip())
            j += 1
        if not cols or not cols[0].startswith("_atom_site."):
            i = j
            continue
        idx = {c.split(".", 1)[1]: k for k, c in enumerate(cols)}
        need = ("label_atom_id", "Cartn_x", "Cartn_y", "Cartn_z")
        if any(n not in idx for n in need):
            raise ValueError(f"{path}: atom_site loop lacks {need}")
        chain_key = ("auth_asym_id" if "auth_asym_id" in idx
                     else "label_asym_id")
        seq_key = ("auth_seq_id" if "auth_seq_id" in idx else "label_seq_id")
        if chain_key not in idx or seq_key not in idx:
            raise ValueError(f"{path}: atom_site loop lacks a chain/seq column")
        alt_key = idx.get("label_alt_id")
        while j < len(text):
            ln = text[j].strip()
            if not ln or ln.startswith(("#", "loop_", "_", "data_")):
                break
            f = ln.split()
            if len(f) < len(cols):
                j += 1
                continue
            if f[idx["label_atom_id"]].strip('"') != "CA":
                j += 1
                continue
            if alt_key is not None and f[alt_key] not in (".", "?", "A"):
                j += 1
                continue
            try:
                resnum = int(f[idx[seq_key]])
                xyz = np.array([float(f[idx["Cartn_x"]]),
                                float(f[idx["Cartn_y"]]),
                                float(f[idx["Cartn_z"]])])
            except ValueError:
                j += 1
                continue
            out.setdefault(f[idx[chain_key]].strip('"'), {})[resnum] = xyz
            j += 1
        i = j
    return out


def read_ca(path) -> dict[str, dict[int, np.ndarray]]:
    """Dispatch on suffix. .cif/.mmcif -> mmCIF reader, else PDB."""
    p = Path(path)
    return (read_ca_cif(p) if p.suffix.lower() in (".cif", ".mmcif")
            else read_ca_pdb(p))


def kabsch_apply(mob_ref: np.ndarray, tgt_ref: np.ndarray,
                 mob_move: np.ndarray) -> np.ndarray:
    """Superpose mob_ref onto tgt_ref; return mob_move under that transform."""
    mc, tc = mob_ref.mean(0), tgt_ref.mean(0)
    h = (mob_ref - mc).T @ (tgt_ref - tc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return (mob_move - mc) @ rot.T + tc


def pep_rmsd_framed(a: dict, b: dict, *, frame_len: int,
                    mhc_chain: str = "A", pep_chain: str = "C"
                    ) -> tuple[float, int, int]:
    """Peptide CA RMSD between two structures in a shared frame.

    `frame_len` is REQUIRED and is the number of leading heavy-chain residues
    used for the superposition: pass GROOVE_180 to match the rest of the repo,
    or HEAVY_CHAIN to superpose on everything. Returns
    (rmsd, n_frame_ca_used, n_peptide_ca).
    """
    mhc_shared = sorted(set(a[mhc_chain]) & set(b[mhc_chain]))
    frame = [r for r in mhc_shared if r <= frame_len]
    pep_shared = sorted(set(a[pep_chain]) & set(b[pep_chain]))
    if len(frame) < 50 or not pep_shared:
        raise ValueError(
            f"frame_len={frame_len} gave only {len(frame)} shared MHC CA "
            f"(of {len(mhc_shared)}) and {len(pep_shared)} shared peptide CA")
    am = np.array([a[mhc_chain][r] for r in frame])
    bm = np.array([b[mhc_chain][r] for r in frame])
    ap = np.array([a[pep_chain][r] for r in pep_shared])
    bp = np.array([b[pep_chain][r] for r in pep_shared])
    d = np.linalg.norm(kabsch_apply(am, bm, ap) - bp, axis=1)
    return float(np.sqrt((d ** 2).mean())), len(frame), len(pep_shared)


if __name__ == "__main__":
    # Self-test on synthetic coordinates: a rigid-body move of the whole
    # complex must give RMSD 0, and a frame mismatch must be detectable.
    rng = np.random.default_rng(0)
    mhc = {i: rng.normal(size=3) * 10 for i in range(1, HEAVY_CHAIN + 1)}
    pep = {i: rng.normal(size=3) for i in range(1, 10)}
    A = {"A": mhc, "C": pep}
    th = 0.7
    rot = np.array([[np.cos(th), -np.sin(th), 0],
                    [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    shift = np.array([5.0, -3.0, 2.0])
    B = {"A": {k: v @ rot.T + shift for k, v in mhc.items()},
         "C": {k: v @ rot.T + shift for k, v in pep.items()}}
    for fl, name in ((GROOVE_180, "GROOVE_180"), (HEAVY_CHAIN, "HEAVY_CHAIN")):
        r, nf, npep = pep_rmsd_framed(A, B, frame_len=fl)
        assert r < 1e-6, f"rigid move should give 0, got {r}"
        assert nf == min(fl, HEAVY_CHAIN), (nf, fl)
        print(f"  {name:<12} rmsd={r:.2e}  frame_ca={nf}  pep_ca={npep}  OK")
    try:
        pep_rmsd_framed(A, B, frame_len=10)
    except ValueError as e:
        print(f"  frame_len=10 correctly refused: {e}")
    else:
        raise AssertionError("a 10-residue frame should have been refused")
    print("structio self-test passed")
