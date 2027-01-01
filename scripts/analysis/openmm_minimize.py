#!/usr/bin/env python3
"""Minimize a dumped structure's energy with OpenMM (amber14 ff14SB + phosaa14SB for SEP).

FEASIBILITY CHECKPOINT, 2026-12-21: no coords.npz -> OpenMM pipeline exists anywhere in
this project. Built from scratch on LS6 because the published OpenMM PyPI wheel is
compiled against numpy 1.x and crashes against numpy 2.x in the local .venv -- confirmed
by direct import (ImportError, numpy ABI mismatch), not a version this script changed.
LS6's own .venv-ls6 already runs OpenMM 8.3.1 successfully elsewhere in this project, so
this is built and tested there, not locally.

No bond list exists in data/processed/structures/<id>.npz for STANDARD residues --
Topology.createStandardBonds() supplies those from OpenMM's own residues.xml. SEP is NOT
in OpenMM's built-in residues.xml (checked directly: 'SEP' not present), so its 9 heavy-
atom intra-residue bonds are added explicitly here, read from forcefields/phosaa14SB.xml's
own <Residue name="SEP"> block -- not re-derived by inspection, to avoid a silent
mismatch between what this script assumes and what the force field template expects.

Usage:
    python3 -I scripts/analysis/openmm_minimize.py --arm <arm_dir> --id <record_id> \
        --sample <k, or 'true' for the crystal>
"""
import argparse
import sys

import numpy as np

sys.path.insert(0, "scripts")
import score_phosbench as SP  # noqa: E402

# NOT OpenMM's own bundled amber14/protein.ff14SB.xml: that packaging namespaces every
# type as "protein-N", "protein-CA" etc. to avoid collisions across its many bundled
# forcefields, but phosaa14SB.xml's own SEP template references bare legacy AMBER type
# names (N, CX, H1, 2C, P, ...) and fails with a KeyError against the namespaced file.
# forcefields/ff14SB_bare.xml is pulled from openmmforcefields' own GitHub conversion of
# the SAME AmberTools 24.8 source (confirmed: identical <DateGenerated>, same conversion
# tool, bare type names) -- the actual intended companion for phosaa14SB.xml.
FF_PROTEIN = "forcefields/ff14SB_bare.xml"
FF_PHOSPHO = "forcefields/phosaa14SB.xml"


def trigonal_h(center, knowns, bond_length):
    """1 missing substituent on an sp2/trigonal-planar center, given 2 known neighbor
    positions: the three unit bond vectors of a planar center sum to ~zero."""
    v = [(_p - center) / np.linalg.norm(_p - center) for _p in knowns]
    d = -(v[0] + v[1]); d /= np.linalg.norm(d)
    return center + d * bond_length


def tetra_h_one(center, knowns, bond_length):
    """1 missing substituent on an sp3/tetrahedral center, given all 3 other neighbors."""
    v = [(_p - center) / np.linalg.norm(_p - center) for _p in knowns]
    d = -(v[0] + v[1] + v[2]); d /= np.linalg.norm(d)
    return center + d * bond_length


def tetra_h_two(center, knowns, bond_length):
    """2 missing substituents (e.g. a CH2's hydrogens) on an sp3 center, given the other
    2 neighbors: placed symmetric about the known pair's bisector, tilted by half the
    ideal tetrahedral angle (109.47/2 = 54.75 deg) out of the knowns' own plane."""
    v1 = (knowns[0] - center) / np.linalg.norm(knowns[0] - center)
    v2 = (knowns[1] - center) / np.linalg.norm(knowns[1] - center)
    a = v1 + v2; a /= np.linalg.norm(a)
    b = np.cross(v1, v2); b /= np.linalg.norm(b)
    theta = np.radians(54.75)
    d1 = -a * np.cos(theta) + b * np.sin(theta)
    d2 = -a * np.cos(theta) - b * np.sin(theta)
    return center + d1 * bond_length, center + d2 * bond_length

# SEP's heavy-atom bonds, read directly from forcefields/phosaa14SB.xml's own
# <Residue name="SEP"> block (not re-derived): N-CA, CA-C, CA-CB, CB-OG, OG-P,
# P-O1P, P-O2P, P-O3P, C-O. Hydrogen bonds (H, HA, HB2, HB3) are added by
# Modeller.addHydrogens() using the same template, so they are not listed here.
SEP_BONDS = [
    ("N", "CA"), ("CA", "C"), ("CA", "CB"), ("CB", "OG"), ("OG", "P"),
    ("P", "O1P"), ("P", "O2P"), ("P", "O3P"), ("C", "O"),
]


def build_metadata(record_id):
    """Per-dump-atom element, residue name, residue serial (within chain), chain index.

    Mirrors score_phosbench.Rec's own remap so this never drifts from the
    convention every RMSD number in the project already uses.
    """
    d = np.load(f"data/processed/structures/{record_id}.npz", allow_pickle=True)
    res, ch, at = d["residues"], d["chains"], d["atoms"]
    elem_src = at["element"]
    atom_res = np.full(len(elem_src), -1, dtype=np.int64)
    for ridx in range(len(res)):
        a0 = int(res["atom_idx"][ridx]); n = int(res["atom_num"][ridx])
        atom_res[a0:a0 + n] = ridx
    atom_chain = np.full(len(elem_src), -1, dtype=np.int64)
    for cidx in range(len(ch)):
        a0 = int(ch["atom_idx"][cidx]); n = int(ch["atom_num"][cidx])
        atom_chain[a0:a0 + n] = cidx
    rn = [n.decode() if isinstance(n, bytes) else str(n) for n in res["name"]]
    return d, res, ch, at, elem_src, atom_res, atom_chain, rn


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True)
    ap.add_argument("--id", required=True)
    ap.add_argument("--sample", default="true",
                    help="'true' for the crystal, or an integer sample index")
    ap.add_argument("--freeze-backbone", action="store_true",
                    help="Set every backbone atom's (N, CA, C, O) mass to 0 before "
                         "minimizing, so OpenMM's own integrator/minimizer treats them "
                         "as fixed (the standard OpenMM technique -- zero mass means "
                         "the equations of motion never move that particle; no "
                         "CustomExternalForce needed). Side chains, including the "
                         "phosphate group, relax freely. This is the restrained variant "
                         "named in the v7 draft as 'already written and ready to run' -- "
                         "it was NOT (checked 2026-12-30, nothing matching 'freeze "
                         "backbone' or 'restrained minim' existed anywhere in the repo "
                         "or on the cluster); this flag is that script, actually built.")
    args = ap.parse_args()

    import openmm
    import openmm.app as app
    import openmm.unit as unit

    ra = SP.Rec(args.id, args.arm)
    ok, msg = ra.order_ok()
    if not ok:
        print(f"!! order check failed: {msg}")
        return 1
    print(f"order_ok: {msg}")

    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(args.id)

    # Dump-order element / resname / chain, via the SAME remap Rec already built.
    n = ra.n_kept
    elem_dump = np.full(n, -1, dtype=np.int64)
    resname_dump = [None] * n
    reschain_dump = np.full(n, -1, dtype=np.int64)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            elem_dump[dump_i] = elem_src[src_i]
            resname_dump[dump_i] = rn[atom_res[src_i]]
            reschain_dump[dump_i] = atom_chain[src_i]
            resnum_dump[dump_i] = atom_res[src_i]
    assert (elem_dump >= 0).all(), "unfilled atom in remap -- order assumption broken"

    if args.sample == "true":
        coords = ra.true
    else:
        coords = ra.pred[int(args.sample)]
    coords_nm = coords * 0.1  # Angstrom -> nm, OpenMM's native length unit

    # --- build the Topology ---
    top = app.Topology()
    chain_objs = {}
    residue_objs = {}
    atom_objs = [None] * n
    for i in range(n):
        c = int(reschain_dump[i])
        if c not in chain_objs:
            chain_objs[c] = top.addChain(id=str(c))
        r = int(resnum_dump[i])
        if r not in residue_objs:
            residue_objs[r] = top.addResidue(resname_dump[i], chain_objs[c])
    # ra.an is SOURCE-ordered (score_phosbench.Rec builds self.an from the source
    # npz's atom names, length == len(elem_src), not n_kept) -- remap it to dump
    # order the same way elem_dump/resname_dump were built above, not by assuming
    # it already matches.
    assert len(ra.an) == len(elem_src), "ra.an is source-ordered, not dump-ordered"
    an_dump = [None] * n
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            an_dump[dump_i] = ra.an[src_i]

    name_to_atomidx = {}
    for i in range(n):
        name_to_atomidx[(int(resnum_dump[i]), an_dump[i])] = i
    last_r_per_chain = {}
    for i in range(n):
        c = int(reschain_dump[i])
        last_r_per_chain[c] = max(last_r_per_chain.get(c, -1), int(resnum_dump[i]))

    sep_residues = sorted(set(r for i, r in enumerate(resnum_dump) if resname_dump[i] == "SEP"))
    other_mod = set(resname_dump[i] for i in range(n) if resname_dump[i] in ("TPO", "PTR"))
    if other_mod:
        raise NotImplementedError(
            f"found modified residue(s) {other_mod} with no explicit bond list here -- "
            "SEP_BONDS only covers SEP. Add TPO/PTR bonds from their own phosaa14SB.xml "
            "templates before trusting this run; do not let them pass through unbonded.")

    # No OXT atom exists anywhere in this dataset's dumps (confirmed directly: 'OXT'
    # never appears in data/processed/structures/<id>.npz's atom names for any record),
    # so every chain's true C-terminal residue is missing its terminal carboxylate
    # oxygen and has no matching AMBER template. Separately, Modeller.addHydrogens()
    # only knows how to protonate the 20 standard amino acids -- SEP (not standard)
    # fails there too ("missing 4 hydrogen atoms": H, HA, HB2, HB3), checked directly.
    # Both are placed geometrically here instead of left for the matcher to fail on.
    # Topology requires each residue's atoms to be added contiguously, so every new atom
    # must be appended to its residue immediately, before any atom of a later residue is
    # added -- not in a separate pass afterward, which is why both happen inline below.
    # BUGFIX (2026-12-24): see matching fix + comment in
    # openmm_energy_scan.build_positions_and_topology -- appending extra
    # atoms' positions to a side list and vstacking it after coords_nm put
    # them at the WRONG row once the topology interleaves them inline right
    # after their owning residue (required for contiguous residue atoms).
    # From the first extra atom onward (the first chain's own OXT), every
    # later atom index read one row too early/late, scrambling beta-2-
    # microglobulin's and the peptide's initial coordinates. Fixed by
    # appending to one position list at the same call site as each
    # top.addAtom(), so row order always matches atom-insertion order.
    all_coords_list = []
    for i in range(n):
        r = int(resnum_dump[i])
        elem = app.Element.getByAtomicNumber(int(elem_dump[i]))
        atom_objs[i] = top.addAtom(an_dump[i], elem, residue_objs[r])
        all_coords_list.append(coords_nm[i])
        c = int(reschain_dump[i])
        at_residue_end = (i == n - 1) or (int(resnum_dump[i + 1]) != r)
        if not at_residue_end:
            continue
        if r in sep_residues:
            byname = {an_dump[j]: j for j in range(n) if int(resnum_dump[j]) == r}
            prev_c = name_to_atomidx.get((r - 1, "C"))
            n_pos, ca_pos = coords_nm[byname["N"]], coords_nm[byname["CA"]]
            c_pos, cb_pos = coords_nm[byname["C"]], coords_nm[byname["CB"]]
            if prev_c is not None and reschain_dump[prev_c] == c:
                h_pos = trigonal_h(n_pos, [ca_pos, coords_nm[prev_c]], 0.101)
            else:
                h_pos = trigonal_h(n_pos, [ca_pos, c_pos], 0.101)  # N-terminus fallback
            ha_pos = tetra_h_one(ca_pos, [n_pos, c_pos, cb_pos], 0.109)
            hb2_pos, hb3_pos = tetra_h_two(cb_pos, [ca_pos, coords_nm[byname["OG"]]], 0.109)
            h_parent = {"H": "N", "HA": "CA", "HB2": "CB", "HB3": "CB"}
            for name, pos in [("H", h_pos), ("HA", ha_pos), ("HB2", hb2_pos), ("HB3", hb3_pos)]:
                h_elem = app.Element.getByAtomicNumber(1)
                h_atom = top.addAtom(name, h_elem, residue_objs[r])
                top.addBond(atom_objs[byname[h_parent[name]]], h_atom)
                all_coords_list.append(pos)
            print(f"  added 4 H to SEP residue {r}")
        if r == last_r_per_chain[c]:
            c_i = name_to_atomidx.get((r, "C"))
            ca_i = name_to_atomidx.get((r, "CA"))
            o_i = name_to_atomidx.get((r, "O"))
            if c_i is None or ca_i is None or o_i is None:
                raise RuntimeError(f"chain {c} residue {r}: missing C/CA/O, can't place OXT")
            oxt_pos = trigonal_h(coords_nm[c_i], [coords_nm[ca_i], coords_nm[o_i]], 0.125)
            oxt_atom = top.addAtom("OXT", app.Element.getByAtomicNumber(8), residue_objs[r])
            top.addBond(atom_objs[c_i], oxt_atom)
            all_coords_list.append(oxt_pos)
            print(f"  added OXT to chain {c} residue {r} ({resname_dump[c_i]})")

    # standard bonds (everything except SEP's intra-residue + its neighbor links)
    top.createStandardBonds()

    # SEP: add the explicit heavy-atom bonds from the force field's own template,
    # plus the two peptide-bond links to its sequence neighbors (N<-prev C, C->next N).
    for r in sep_residues:
        for a1, a2 in SEP_BONDS:
            i1, i2 = name_to_atomidx.get((r, a1)), name_to_atomidx.get((r, a2))
            if i1 is not None and i2 is not None:
                top.addBond(atom_objs[i1], atom_objs[i2])
        n_idx = name_to_atomidx.get((r, "N"))
        c_idx = name_to_atomidx.get((r, "C"))
        prev_c = name_to_atomidx.get((r - 1, "C"))
        next_n = name_to_atomidx.get((r + 1, "N"))
        if n_idx is not None and prev_c is not None and reschain_dump[prev_c] == reschain_dump[n_idx]:
            top.addBond(atom_objs[prev_c], atom_objs[n_idx])
        if c_idx is not None and next_n is not None and reschain_dump[next_n] == reschain_dump[c_idx]:
            top.addBond(atom_objs[c_idx], atom_objs[next_n])

    n_bonds = sum(1 for _ in top.bonds())
    print(f"topology built: {top.getNumAtoms()} atoms, {n_bonds} bonds, "
          f"{len(sep_residues)} SEP residue(s)")

    all_coords_nm = np.array(all_coords_list)
    positions = all_coords_nm * unit.nanometer

    ff = app.ForceField(FF_PROTEIN, FF_PHOSPHO)
    modeller = app.Modeller(top, positions)
    print("adding hydrogens...")
    modeller.addHydrogens(ff)
    print(f"after addHydrogens: {modeller.topology.getNumAtoms()} atoms")

    system = ff.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff,
                              constraints=None)

    n_frozen = 0
    if args.freeze_backbone:
        BACKBONE_NAMES = {"N", "CA", "C", "O"}
        for atom in modeller.topology.atoms():
            if atom.name in BACKBONE_NAMES:
                system.setParticleMass(atom.index, 0.0 * unit.dalton)
                n_frozen += 1
        print(f"froze {n_frozen} backbone atoms (mass -> 0); side chains (incl. "
              f"phosphate groups) are free to relax")

    integrator = openmm.VerletIntegrator(1.0 * unit.femtosecond)
    context = openmm.Context(system, integrator)
    context.setPositions(modeller.positions)

    state0 = context.getState(getEnergy=True)
    e0 = state0.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
    print(f"potential energy BEFORE minimization: {e0:.2f} kcal/mol")

    openmm.LocalEnergyMinimizer.minimize(context, maxIterations=2000)
    state1 = context.getState(getEnergy=True, getPositions=True)
    e1 = state1.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
    print(f"potential energy AFTER minimization:  {e1:.2f} kcal/mol")
    if args.freeze_backbone:
        moved = np.linalg.norm(
            (state1.getPositions(asNumpy=True) - modeller.positions.value_in_unit(unit.nanometer) * unit.nanometer)
            .value_in_unit(unit.angstrom), axis=-1)
        bb_idx = [a.index for a in modeller.topology.atoms() if a.name in {"N", "CA", "C", "O"}]
        sc_idx = [a.index for a in modeller.topology.atoms() if a.name not in {"N", "CA", "C", "O"}]
        print(f"max backbone displacement: {moved[bb_idx].max():.4f} A (should be ~0 -- sanity check on the freeze)")
        print(f"max side-chain displacement: {moved[sc_idx].max():.4f} A")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
