#!/usr/bin/env python3
"""Real-forcefield interface score, extending scripts/interface_score.py's
truth-free design (reports/RESULT_interface_rerank.md) with the thing that
report explicitly named as the blocker and reports/RESULT_physics_recognition.md
confirmed: a real MM-GBSA-style energy needs phosphoserine forcefield
parameters, which this project now has (forcefields/phosaa14SB.xml) but has
never combined with implicit solvent or Ernest's resampling protocol.

METHOD, per Ernest's email + slides (CAR_energy_protocol.pdf, 2026-12-24):
  1. Start from one predicted backbone (Boltz/Gibbs sample, held fixed).
  2. Resample side chains only, backbone under a strong harmonic restraint
     (ALL chains, not just the groove -- confirmed necessary 2026-12-23: a
     groove-only restraint still let the free peptide backbone drift under
     minimization even when it should not have moved at all; see
     reports/CORRECTION_openmm_position_topology_misalignment.md for the
     separate coordinate-indexing bug found and fixed on the way there).
  3. Minimize each resampled snapshot with OpenMM (implicit solvent, GBSA
     OBC2) -- the "real physics" step reports/RESULT_physics_recognition.md
     said was blocked on missing SEP parameters.
  4. Score each minimized sample: interface energy = attraction + 0.55 *
     repulsion (Ernest's modified-LJ weighting) summed over inter-chain atom
     pairs within a 6 A cutoff for residue pairs with Ca-Ca <= 15 A, PLUS a
     real Coulomb term read from the same NonbondedForce (not an assigned
     formal charge like interface_score.py's own honestly-labelled proxy).
  5. Average over N resampled instances -> interface score +/- SE per pose,
     Ernest's own reporting convention.
  6. PAIRED COMPARISON (run separately, see pair_backbones.py once built):
     score SER6 and SEP6 on every available starting backbone, difference
     per backbone, then average the differences -- cancels backbone-specific
     prediction noise, per CAR_energy_protocol.pdf pages 3-4.

SIDE-CHAIN RESAMPLING, SCOPED DOWN FROM A FULL ROTAMER LIBRARY. A true
multi-chi rotamer tree (chi1/chi2/chi3 per residue type) is the more faithful
version of Ernest's "152 sites, 36 draws", but building and validating that
tree for every residue type was not worth blocking this on. v1 instead treats
each interface residue's side chain beyond CB as ONE rigid body and rotates it
by a random angle about the CA-CB axis -- a real conformational perturbation,
just a coarser one than a full chi-tree. The modified residue's phosphate gets
an ADDITIONAL, independent rotation about the OG-P axis (same math as
scripts/analysis/rotamer_sweep_check.py, already validated this project),
since the phosphate's own orientation is the thing most directly relevant to
Ernest's question and a CA-CB-only rotation of the SER/SEP side chain does not
reach it (OG-P is downstream of a different axis).

FULL CHI-TREE SAMPLING IS THE NATURAL NEXT STEP IF THIS SHOWS SIGNAL, not a
silent gap: said here, once, so it is not forgotten.

HONEST LIMITS, inherited and extended from interface_score.py:
  - Not a binding-affinity predictor ("Binding affinity requires separate
    evidence" -- Ernest's own slide).
  - The backbone is NEVER asked to move here. This script answers "given this
    backbone (right or wrong), how does the interface energy respond to
    phosphorylation", not "is this backbone correct" -- deliberately
    different from (and complementary to) openmm_minimized_rmsd_test.py.
  - VALIDATE BEFORE TRUSTING A RANKING: a prior attempt at a hand-rolled
    "physical score" in this exact project (scripts/score_joint_repack.py,
    reports/RESULT_rotamer_selection_not_conditioning.md finding 7) was found,
    by independent audit, to score a real 2.6 A salt bridge as exactly zero
    due to a term-cancellation bug. Before trusting ANY comparison from this
    script, run --selfcheck (below): confirms a real crystal Arg-phosphate
    salt bridge contact scores net-favourable, not zero or positive.
  - SCORE THE WHOLE PHOSPHATE GROUP, never just the phosphorus atom alone
    (reports/RESULT_rotamer_selection_not_conditioning.md finding 1: a 2-torus
    can put P on the crystal's point while its own oxygens are 0.2-1.6 A off).
    This script's interface energy already sums over all phosphate atoms by
    construction (it is not atom-selective), so this is satisfied by design,
    not by a special case -- noted so a future edit does not reintroduce it.
"""
import argparse
import copy
import json
import sys
import time

import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import (FF_PROTEIN, FF_PHOSPHO, build_metadata,  # noqa: E402
                              trigonal_h, tetra_h_one, tetra_h_two)
from openmm_energy_scan import build_positions_and_topology  # noqa: E402

CA_CUTOFF_NM = 1.5     # 15 A, Ernest's residue-pair prefilter
ATOM_CUTOFF_NM = 0.6   # 6 A, Ernest's atom-pair cutoff
REPULSION_WEIGHT = 0.55  # Ernest's modified-LJ weighting
SIDECHAIN_ROT_DEG = 40.0  # max |rotation| about CA-CB per resample draw
BACKBONE_ATOMS = {"N", "CA", "C", "O"}

# Which atom marks "the rest of the side chain beyond CB" for each residue --
# everything NOT in BACKBONE_ATOMS and not CB itself rotates together as a
# rigid body about the CA-CB axis. (Gly has no CB; Ala/Pro have no further
# atoms worth perturbing and are skipped.)
NO_RESAMPLE = {"GLY", "ALA", "PRO"}


def local_rotation_matrix(axis_point, axis_dir, deg):
    axis_dir = axis_dir / np.linalg.norm(axis_dir)
    th = np.radians(deg)
    c, s = np.cos(th), np.sin(th)
    def apply(p):
        v = p - axis_point
        return axis_point + v * c + np.cross(axis_dir, v) * s + axis_dir * np.dot(axis_dir, v) * (1 - c)
    return apply


def resample_one_residue(coords_nm, idx_by_name, rng):
    """Rotate everything beyond CB about the CA-CB axis by a random angle.
    idx_by_name: {atom_name: dump_index} for this one residue. Mutates a COPY
    of coords_nm, returns it; the caller owns the original."""
    if "CA" not in idx_by_name or "CB" not in idx_by_name:
        return coords_nm
    ca = coords_nm[idx_by_name["CA"]]
    cb = coords_nm[idx_by_name["CB"]]
    deg = rng.uniform(-SIDECHAIN_ROT_DEG, SIDECHAIN_ROT_DEG)
    rot = local_rotation_matrix(cb, cb - ca, deg)
    out = coords_nm.copy()
    for name, i in idx_by_name.items():
        if name in BACKBONE_ATOMS or name == "CB":
            continue
        out[i] = rot(coords_nm[i])
    return out


def resample_phosphate(coords_nm, idx_by_name, rng):
    """Independent rotation of P/O1P/O2P/O3P about the OG-P axis, same
    geometry rotamer_sweep_check.py already validated. Applied IN ADDITION
    to the CA-CB rotation above (which does not reach the phosphate, since OG
    moves with the CB-rooted rigid body but P/oxygens rotate about a
    DIFFERENT axis relative to OG)."""
    needed = {"OG", "P", "O1P", "O2P", "O3P"}
    if not needed <= set(idx_by_name):
        return coords_nm
    og = coords_nm[idx_by_name["OG"]]
    p = coords_nm[idx_by_name["P"]]
    deg = rng.uniform(0, 360)
    rot = local_rotation_matrix(og, p - og, deg)
    out = coords_nm.copy()
    for name in ("O1P", "O2P", "O3P"):
        out[idx_by_name[name]] = rot(coords_nm[idx_by_name[name]])
    return out


def interface_pairs_nm(coords_nm, peptide_res_atoms, receptor_res_atoms):
    """Residue pairs (peptide_key, receptor_key) with CA-CA <= CA_CUTOFF_NM."""
    pairs = []
    for pk, patoms in peptide_res_atoms.items():
        if "CA" not in patoms:
            continue
        pca = coords_nm[patoms["CA"]]
        for rk, ratoms in receptor_res_atoms.items():
            if "CA" not in ratoms:
                continue
            if np.linalg.norm(pca - coords_nm[ratoms["CA"]]) <= CA_CUTOFF_NM:
                pairs.append((pk, rk))
    return pairs


def build_full_residue_atom_map(pre_top, modeller_top, resnum_dump, reschain_dump):
    """{(chain, resnum): {atom_name: post_addHydrogens_particle_index}}, for
    EVERY atom including hydrogens addHydrogens() added. Needed because AMBER
    partitions charge bond-polarization style: e.g. Arg's guanidinium
    nitrogens (NE/NH1/NH2) carry NEGATIVE partial charge (-0.26 to -0.70 in
    ff14SB) while the attached hydrogens carry the actual positive charge
    (+0.3 to +0.45) -- confirmed directly this session: SEP379:O1P -- ARG380:NE
    is a real 2.7 A contact but scores REPULSIVE (both atoms negative) if
    hydrogens are excluded, because the heavy nitrogen alone is the wrong
    atom to pair against an anion; the real favourable contact is each
    guanidinium H to the phosphate oxygen. A residue-atom map built only from
    the pre-addHydrogens heavy-atom dump (what this script used before this
    fix) cannot see those hydrogens at all, so any Coulomb sum from it is
    missing exactly the atoms AMBER's charge scheme relies on for
    electrostatics to look like real chemistry.

    addHydrogens() only ADDS atoms within existing residues, never reorders or
    adds residues, so (chain index, residue index within chain) identifies
    the same residue before and after.

    IMPORTANT, fixed 2026-12-24: an earlier version of this looked up each
    residue's resnum as resnum_dump[atom.index] -- but build_positions_and_
    topology inserts 'extra' atoms (SEP's placed hydrogens, each chain's
    OXT) INLINE, so atom.index drifts away from the original dump index by
    however many extra atoms were inserted earlier in the structure, with no
    error raised. Confirmed this silently returns the WRONG resnum for
    residues after the first insertion point (a standalone repro on 7cir
    asking for resnum 379 by this method returned a PHE residue instead of
    the real SEP). Fixed by matching residues to resnum by POSITION
    (residue_order_to_resnum), never by raw atom.index -- see that
    function's docstring for why position survives extra-atom insertion
    when index does not."""
    order_map = residue_order_to_resnum(resnum_dump, reschain_dump)
    pre_chain_pos = {}
    resnum_of_reskey = {}
    for ci, chain in enumerate(pre_top.chains()):
        pos = pre_chain_pos.get(ci, 0)
        for ri, r in enumerate(chain.residues()):
            resnum_of_reskey[(ci, ri)] = order_map.get((ci, pos), None)
            pos += 1
        pre_chain_pos[ci] = pos

    out = {}
    for ci, chain in enumerate(modeller_top.chains()):
        for ri, r in enumerate(chain.residues()):
            resnum = resnum_of_reskey.get((ci, ri))
            if resnum is None:
                continue
            key = (ci, resnum)
            for atom in r.atoms():
                out.setdefault(key, {})[atom.name] = atom.index
    return out


def build_exclusion_set(system):
    """Pairs the System's own NonbondedForce excludes or 1-4-scales (bonded,
    1-2 and 1-3 neighbors, scaled 1-4s). A manual pairwise LJ/Coulomb sum that
    does not know about covalent bonds will score a directly-bonded pair (e.g.
    two adjacent peptide residues' backbone C-N) as if it were a severe steric
    clash -- confirmed this session: SEP379-ARG380 (adjacent peptide positions
    4-5, backbone-bonded) produced +282,854 kJ/mol from 93 'contacts' before
    this fix, because the C-N peptide bond itself was being scored as a
    nonbonded repulsion. Returns {(min(i,j),max(i,j)): (qprod_scale, sigma,
    epsilon)} for every exception, where qprod_scale multiplies q_i*q_j
    directly (OpenMM stores the already-combined charge product for
    exceptions, not per-particle charges) -- 0 for a fully excluded pair."""
    nb = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
    exc = {}
    for i in range(nb.getNumExceptions()):
        p1, p2, qprod, sigma, eps = nb.getExceptionParameters(i)
        exc[(min(p1, p2), max(p1, p2))] = (qprod, sigma, eps)
    return exc


def interface_energy(positions_nm, nb_params, peptide_res_atoms, receptor_res_atoms,
                      exclusions, by_residue=False):
    """attraction + 0.55*repulsion (LJ) + Coulomb, over atom pairs < 6 A within
    residue pairs with CA-CA <= 15 A. Everything here -- positions_nm,
    nb_params, the two residue-atom maps, exclusions -- is indexed by the
    System's own post-addHydrogens particle index uniformly (see
    build_full_residue_atom_map), so no index translation is needed; this
    also means hydrogens are included, which matters for AMBER's charge
    scheme (see build_full_residue_atom_map's docstring -- the favourable
    part of a salt bridge is carried by the donor's hydrogens, not its heavy
    atom, so excluding them silently drops the real electrostatics).

    by_residue=True additionally accumulates the same lj/coulomb/total split
    per receptor residue (Ernest's step 6: decompose by residue), returned
    under a new "by_residue" key, string-keyed ("chain:resnum") for JSON
    safety. Purely additive: every existing key and every existing caller's
    behaviour is unchanged when by_residue is omitted (the default)."""
    pairs = interface_pairs_nm(positions_nm, peptide_res_atoms, receptor_res_atoms)
    total_lj, total_coul, n_contacts, n_excluded = 0.0, 0.0, 0, 0
    ONE_4PI_EPS0 = 138.935458  # kJ/mol*nm per e^2, OpenMM's own constant
    seen = set()
    per_res = {} if by_residue else None
    for pk, rk in pairs:
        if by_residue:
            rkey = f"{rk[0]}:{rk[1]}"
            per_res.setdefault(rkey, {"lj_score": 0.0, "coulomb": 0.0})
        for pname, pi in peptide_res_atoms[pk].items():
            for rname, ri in receptor_res_atoms[rk].items():
                key = (pi, ri)
                if key in seen:
                    continue
                seen.add(key)
                d = np.linalg.norm(positions_nm[pi] - positions_nm[ri])
                if d > ATOM_CUTOFF_NM or d < 1e-6:
                    continue
                exc_key = (min(pi, ri), max(pi, ri))
                if exc_key in exclusions:
                    qprod, sigma_e, eps_e = exclusions[exc_key]
                    qprod = qprod.value_in_unit(qprod.unit) if hasattr(qprod, "value_in_unit") else qprod
                    sigma = sigma_e.value_in_unit(sigma_e.unit) if hasattr(sigma_e, "value_in_unit") else sigma_e
                    epsilon = eps_e.value_in_unit(eps_e.unit) if hasattr(eps_e, "value_in_unit") else eps_e
                    if epsilon == 0.0 and qprod == 0.0:
                        n_excluded += 1
                        continue  # fully excluded (1-2, 1-3) -- not a real nonbonded contact
                    qp_qr = qprod
                else:
                    qp, sp, ep = nb_params[pi]
                    qr, sr, er = nb_params[ri]
                    sigma = 0.5 * (sp + sr)
                    epsilon = np.sqrt(ep * er)
                    qp_qr = qp * qr
                step_lj = 0.0
                if sigma > 0 and epsilon > 0:
                    sr6 = (sigma / d) ** 6
                    lj = 4 * epsilon * (sr6 ** 2 - sr6)
                    attraction = min(lj, 0.0)
                    repulsion = max(lj, 0.0)
                    step_lj = attraction + REPULSION_WEIGHT * repulsion
                    total_lj += step_lj
                step_coul = ONE_4PI_EPS0 * qp_qr / d
                total_coul += step_coul
                n_contacts += 1
                if by_residue:
                    per_res[rkey]["lj_score"] += step_lj
                    per_res[rkey]["coulomb"] += step_coul
    out = {"lj_score": total_lj, "coulomb": total_coul,
           "total": total_lj + total_coul, "n_contacts": n_contacts,
           "n_excluded_bonded": n_excluded}
    if by_residue:
        for v in per_res.values():
            v["total"] = v["lj_score"] + v["coulomb"]
        out["by_residue"] = per_res
    return out


def selfcheck(args):
    """Confirm a real crystal Arg-NE/phosphate-O salt bridge (~2.6-3.3 A, per
    reports/salt_bridge_occupancy.py's own cutoff convention) scores net
    FAVOURABLE under interface_energy(), not zero or positive -- the exact
    failure mode reports/RESULT_rotamer_selection_not_conditioning.md finding
    7 found in this project's own prior hand-rolled score."""
    import openmm.app as app
    import openmm.unit as unit

    ra = SP.Rec(args.id, args.arm)
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(args.id)
    n = ra.n_kept
    elem_dump = np.full(n, -1, dtype=np.int64)
    resname_dump = [None] * n
    reschain_dump = np.full(n, -1, dtype=np.int64)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    for si, di in enumerate(ra.remap):
        if di >= 0:
            elem_dump[di] = elem_src[si]
            resname_dump[di] = rn[atom_res[si]]
            reschain_dump[di] = atom_chain[si]
            resnum_dump[di] = atom_res[si]
    an_dump = [None] * n
    for si, di in enumerate(ra.remap):
        if di >= 0:
            an_dump[di] = ra.an[si]
    name_to_atomidx = {}
    for i in range(n):
        name_to_atomidx[(int(resnum_dump[i]), an_dump[i])] = i
    last_r_per_chain = {}
    for i in range(n):
        c = int(reschain_dump[i])
        last_r_per_chain[c] = max(last_r_per_chain.get(c, -1), int(resnum_dump[i]))
    sep_residues = sorted(set(r for i, r in enumerate(resnum_dump) if resname_dump[i] == "SEP"))

    ff = app.ForceField(FF_PROTEIN, FF_PHOSPHO)
    top, coords_nm = build_positions_and_topology(
        ra, args.id, "true", app, elem_dump, resname_dump, reschain_dump, resnum_dump,
        an_dump, name_to_atomidx, last_r_per_chain, sep_residues)
    modeller = app.Modeller(top, coords_nm * unit.nanometer)
    modeller.addHydrogens(ff)
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff, constraints=None)

    # everything below is indexed by the System's own post-addHydrogens
    # particle index -- positions, charges, residue atom maps, exclusions --
    # uniformly, so hydrogens (which carry the real charge in AMBER's
    # guanidinium parameterization, see build_full_residue_atom_map) are
    # never silently dropped.
    res_map = build_full_residue_atom_map(top, modeller.topology, resnum_dump, reschain_dump)
    n_post = system.getNumParticles()
    positions_nm = np.array(modeller.positions.value_in_unit(unit.nanometer))

    nb = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
    nb_params = {}
    for i in range(n_post):
        q, sigma, eps = nb.getParticleParameters(i)
        nb_params[i] = (q.value_in_unit(unit.elementary_charge),
                        sigma.value_in_unit(unit.nanometer),
                        eps.value_in_unit(unit.kilojoule_per_mole))

    # find the salt-bridge pair itself: SEP's phosphate oxygens vs the nearest
    # ARG guanidinium N, from the known salt_bridge_occupancy.py convention
    sep_resnum = sep_residues[0] if sep_residues else None
    if sep_resnum is None:
        print("no SEP residue in this record -- cannot selfcheck the salt bridge, skip")
        return 0
    sep_key = next((k for k in res_map if k[1] == sep_resnum), None)
    if sep_key is None:
        print(f"could not locate SEP{sep_resnum} in the post-addHydrogens residue map")
        return 1
    sep_atoms = res_map[sep_key]
    # the salt bridge is O...N (the oxygens carry the phosphate's negative
    # charge; P itself is typically partial-POSITIVE in AMBER-style phosphate
    # parameters, so an N-P contact is chemically repulsive, not a salt
    # bridge) -- match salt_bridge_occupancy.py's own convention (PHOS_O only,
    # P excluded) rather than searching all four atoms for "closest".
    oxy_atoms = {a: i for a, i in sep_atoms.items() if a in ("O1P", "O2P", "O3P")}
    best = None
    for key, atoms in res_map.items():
        if key == sep_key:
            continue
        # BUGFIX (2026-12-25, independent audit): must be a different CHAIN,
        # not merely a different residue. Unfiltered, this search can land on
        # an intra-peptide, covalently-bonded neighbor (e.g. SEP379-ARG380,
        # adjacent peptide positions 4-5 -- see build_exclusion_set's own
        # docstring) rather than a genuine cross-chain receptor contact,
        # which would validate the wrong code path entirely: a 1-4-scaled
        # bonded interaction instead of the real, unscaled, cross-chain
        # nonbonded one that production scoring depends on.
        if key[0] == sep_key[0]:
            continue
        for aname, ai in atoms.items():
            if aname not in ("NE", "NH1", "NH2", "HE", "HH11", "HH12", "HH21", "HH22"):
                continue
            for oname, oi in oxy_atoms.items():
                d = np.linalg.norm(positions_nm[ai] - positions_nm[oi]) * 10.0  # nm->A
                if best is None or d < best[0]:
                    best = (d, key, aname, oname)
    if best is None or best[0] > 5.0:
        print(f"no close Arg-phosphate contact found in {args.id} (best={best}) -- "
              f"try a record/arm known to have one (see salt_bridge_occupancy.py)")
        return 0
    print(f"closest Arg-phosphate contact: {best[0]:.2f} A "
          f"(resnum {best[1][1]}:{best[2]} -- SEP{sep_resnum}:{best[3]})")

    arg_key = best[1]
    peptide_res_atoms = {sep_key: sep_atoms}
    receptor_res_atoms = {arg_key: res_map[arg_key]}
    exclusions = build_exclusion_set(system)
    e = interface_energy(positions_nm, nb_params, peptide_res_atoms, receptor_res_atoms,
                          exclusions)
    print(f"interface_energy on JUST this one salt-bridge pair: {json.dumps(e)}")
    verdict = "PASS (net favourable)" if e["total"] < -0.1 else "FAIL (not net favourable)"
    print(f"SELFCHECK: {verdict}")
    return 0 if e["total"] < -0.1 else 1


def residue_order_to_resnum(resnum_dump, reschain_dump):
    """{(chain, residue_position_within_chain): resnum}, built by walking the
    ORIGINAL dump in order and recording each new (chain,resnum) the first
    time it's seen. This avoids ANY lookup by atom.index into resnum_dump,
    which is unsafe once extra atoms (see full_topology_resnum_reschain) have
    shifted topology indices away from dump indices -- residue CREATION
    ORDER is never disturbed by extra-atom insertion (extra atoms only add
    atoms within an existing residue, never a new one), so matching by
    position-in-sequence is robust where matching by index is not."""
    out = {}
    counts = {}
    last_seen = {}
    for i in range(len(resnum_dump)):
        c, r = int(reschain_dump[i]), int(resnum_dump[i])
        if last_seen.get(c) == r:
            continue
        last_seen[c] = r
        pos = counts.get(c, 0)
        out[(c, pos)] = r
        counts[c] = pos + 1
    return out


def full_topology_resnum_reschain(top, resnum_dump, reschain_dump):
    """resnum_dump/reschain_dump (from build_metadata) only cover the
    original n-atom dump; build_positions_and_topology ALSO adds 'extra'
    atoms inline (SEP's placed hydrogens, each chain's OXT), so later
    topology atom indices do NOT equal the original dump index they came
    from -- looking one up by atom.index (an earlier version of this
    function did exactly that) silently returns a DIFFERENT atom's resnum
    once enough extra atoms have been inserted earlier in the chain, with no
    error. Fixed by matching residues to resnum by POSITION (the k-th
    residue created in chain c corresponds to residue_order_to_resnum's
    (c,k) entry), never by index."""
    order_map = residue_order_to_resnum(resnum_dump, reschain_dump)
    chain_pos = {}
    n_total = sum(1 for _ in top.atoms())
    full_resnum = np.full(n_total, -1, dtype=np.int64)
    full_reschain = np.full(n_total, -1, dtype=np.int64)
    for ci, chain in enumerate(top.chains()):
        pos = chain_pos.get(ci, 0)
        for res in chain.residues():
            rn = order_map.get((ci, pos), -1)
            for atom in res.atoms():
                full_resnum[atom.index] = rn
                full_reschain[atom.index] = ci
            pos += 1
        chain_pos[ci] = pos
    return full_resnum, full_reschain


DONOR_LOCAL_PHOS_NM = {
    # 7CIR's own real, crystallographically observed SEP379 phosphate, in the
    # local CA-CB-OG frame (origin=OG, x=normalize(OG-CB), y=orthogonalized
    # CA-CB wrt x, z=cross(x,y)). Borrowed, not invented: this is the exact
    # geometry already used for this transplant in the Gibbs-ensemble
    # exploration (gibbs_stage2_phospho_openmm.py, computed via
    # mechanism_clash_test.get_phospho_local_geom on LS6, 2026-12-23), here
    # converted from that script's Angstrom convention to this file's nm
    # (/10). Self-consistency verified 2026-12-25: re-applying this to
    # 7CIR's OWN CA/CB/OG frame reproduces its real P/O1P/O2P/O3P positions
    # to <1e-4 A -- confirms local_frame/to_global/this geometry round-trip
    # correctly before trusting them on a different host residue.
    "P":   np.array([0.6449306, -1.3682709, -0.5526823]) * 0.1,
    "O1P": np.array([-0.05273606, -1.7791849, -1.9456968]) * 0.1,
    "O2P": np.array([0.43804157, -2.5487468, 0.51991373]) * 0.1,
    "O3P": np.array([2.2096083, -1.0949174, -0.8043138]) * 0.1,
}


def _local_frame(ca, cb, og):
    x = og - cb
    x = x / np.linalg.norm(x)
    v = ca - cb
    v = v - np.dot(v, x) * x
    y = v / np.linalg.norm(v)
    z = np.cross(x, y)
    return og, x, y, z


def _to_global(local_xyz, origin, x, y, z):
    return origin + local_xyz[0] * x + local_xyz[1] * y + local_xyz[2] * z


def phosphorylate_by_index(top, coords_nm, full_resnum, full_reschain, target_resnum, rename):
    """Inverse of dephosphorylate_by_index: build a new Topology + coords with
    a phosphate (P, O1P, O2P, O3P) grafted onto the SER residue identified by
    target_resnum, for Ernest's thermodynamic-cycle comparison across
    backbone conformations (e.g. phosphorylating 7CIQ's native SER379 to
    compare against 7CIR's own real SEP379, on each backbone's own
    experimentally observed conformation).

    target_resnum is located via full_resnum, the position-safe array from
    full_topology_resnum_reschain -- never by a raw atom.index lookup,
    matching this file's established discipline after the index-vs-position
    bug found (and fixed) twice elsewhere in it.

    The graft itself uses DONOR_LOCAL_PHOS_NM, expressed in the *local*
    CA-CB-OG frame of the SER actually being mutated, so it adapts to that
    residue's own real backbone/CB/OG geometry rather than assuming it
    matches 7CIR's.

    SEP's own hydrogens (H, HA, HB2, HB3) are placed explicitly here too, by
    the same geometric convention build_positions_and_topology already uses
    for every NATIVELY phosphorylated SEP residue (trigonal_h/tetra_h_one/
    tetra_h_two) -- NOT left for the later, generic Modeller.addHydrogens()
    call in run_one_backbone to handle, because that call has no placement
    rule for a non-standard residue like SEP even once its bonds and
    forcefield template are correct (confirmed directly while building the
    Gibbs-ensemble phospho transplant: addHydrogens raised "No template
    found ... missing 4 H atoms" on an otherwise-correct SEP residue).

    Mirrors dephosphorylate_by_index's rebuild-from-scratch pattern (OpenMM's
    Topology has no index-preserving atom-insertion API); inverse direction,
    so there is no "old" atom for the new ones to inherit an index from --
    this function computes their resnum/reschain directly instead of
    returning an old_to_new map for the caller to re-derive them with.

    Returns new_top, new_coords, new_resnum, new_reschain (all length
    len(new_coords), i.e. the full post-mutation atom count).
    """
    import openmm.app as app

    # locate the target residue's own N/CA/C/CB/OG, and (if it isn't first in
    # its chain) the previous residue's C, needed for trigonal_h's H-on-N
    # placement -- same inputs build_positions_and_topology's own SEP-H
    # placement uses.
    byname = {}
    for chain in top.chains():
        residues = list(chain.residues())
        for ridx, res in enumerate(residues):
            res_atoms = list(res.atoms())
            if not any(full_resnum[a.index] == target_resnum for a in res_atoms):
                continue
            for a in res_atoms:
                byname[a.name] = coords_nm[a.index]
            if ridx > 0:
                prev_c = next((a for a in residues[ridx - 1].atoms() if a.name == "C"), None)
                if prev_c is not None:
                    byname["_prev_C"] = coords_nm[prev_c.index]
    for req in ("N", "CA", "C", "CB", "OG"):
        if req not in byname:
            raise ValueError(f"--phosphorylate {target_resnum}: missing {req} atom "
                              f"-- is this really a SER residue?")
    n_pos, ca_pos, c_pos, cb_pos, og_pos = (byname["N"], byname["CA"], byname["C"],
                                             byname["CB"], byname["OG"])
    origin, x, y, z = _local_frame(ca_pos, cb_pos, og_pos)
    new_phos_nm = {name: _to_global(loc, origin, x, y, z) for name, loc in DONOR_LOCAL_PHOS_NM.items()}
    if "_prev_C" in byname:
        h_pos = trigonal_h(n_pos, [ca_pos, byname["_prev_C"]], 0.101)
    else:
        h_pos = trigonal_h(n_pos, [ca_pos, c_pos], 0.101)
    ha_pos = tetra_h_one(ca_pos, [n_pos, c_pos, cb_pos], 0.109)
    hb2_pos, hb3_pos = tetra_h_two(cb_pos, [ca_pos, og_pos], 0.109)
    new_h_nm = {"H": h_pos, "HA": ha_pos, "HB2": hb2_pos, "HB3": hb3_pos}
    h_parent_name = {"H": "N", "HA": "CA", "HB2": "CB", "HB3": "CB"}

    new_top = app.Topology()
    old_to_new_atom = {}
    new_coords, new_resnum, new_reschain = [], [], []
    parent_new_atom = {}
    og_new_atom = None
    phos_new_atoms = {}
    h_new_atoms = {}
    for chain in top.chains():
        nchain = new_top.addChain(chain.id)
        for res in chain.residues():
            new_name = rename.get(res.index, res.name)
            nres = new_top.addResidue(new_name, nchain, res.id)
            res_atoms = list(res.atoms())
            is_target = any(full_resnum[a.index] == target_resnum for a in res_atoms)
            for atom in res_atoms:
                natom = new_top.addAtom(atom.name, atom.element, nres)
                old_to_new_atom[atom.index] = natom
                new_coords.append(coords_nm[atom.index])
                new_resnum.append(full_resnum[atom.index])
                new_reschain.append(full_reschain[atom.index])
                if is_target and atom.name in ("N", "CA", "CB", "OG"):
                    parent_new_atom[atom.name] = natom
                if is_target and atom.name == "OG":
                    og_new_atom = natom
            if is_target:
                chain_of_target = full_reschain[res_atoms[0].index]
                for name in ("P", "O1P", "O2P", "O3P"):
                    elem = app.Element.getByAtomicNumber(15 if name == "P" else 8)
                    natom = new_top.addAtom(name, elem, nres)
                    phos_new_atoms[name] = natom
                    new_coords.append(new_phos_nm[name])
                    new_resnum.append(target_resnum)
                    new_reschain.append(chain_of_target)
                for name in ("H", "HA", "HB2", "HB3"):
                    h_atom = new_top.addAtom(name, app.Element.getByAtomicNumber(1), nres)
                    h_new_atoms[name] = h_atom
                    new_coords.append(new_h_nm[name])
                    new_resnum.append(target_resnum)
                    new_reschain.append(chain_of_target)
    if og_new_atom is None:
        raise RuntimeError(f"--phosphorylate {target_resnum}: OG atom not found while rebuilding topology")
    for b in top.bonds():
        new_top.addBond(old_to_new_atom[b.atom1.index], old_to_new_atom[b.atom2.index])
    new_top.addBond(og_new_atom, phos_new_atoms["P"])
    new_top.addBond(phos_new_atoms["P"], phos_new_atoms["O1P"])
    new_top.addBond(phos_new_atoms["P"], phos_new_atoms["O2P"])
    new_top.addBond(phos_new_atoms["P"], phos_new_atoms["O3P"])
    for name, parent_name in h_parent_name.items():
        new_top.addBond(parent_new_atom[parent_name], h_new_atoms[name])
    return new_top, np.array(new_coords), np.array(new_resnum), np.array(new_reschain)


def dephosphorylate_by_index(top, coords_nm, drop_atom_indices, rename):
    """Build a new Topology + coords with the atoms in drop_atom_indices (and
    any bond touching them) removed, and rename[old_res_index] applied to any
    residue whose index is a key. drop_atom_indices and rename both refer to
    pre-addHydrogens atom.index / residue identity from `top` (the Topology
    build_positions_and_topology returns, before Modeller.addHydrogens).
    Also returns new_to_old, a list where new_to_old[new_atom_index] =
    old_atom_index -- callers need this to re-derive resnum_dump/reschain_dump
    in the new index space, since removing atoms shifts every later index."""
    import openmm.app as app
    drop = set(drop_atom_indices)
    new_top = app.Topology()
    old_to_new_atom = {}
    new_coords = []
    new_to_old = []
    for chain in top.chains():
        nchain = new_top.addChain(chain.id)
        for res in chain.residues():
            new_name = rename.get(res.index, res.name)
            nres = new_top.addResidue(new_name, nchain, res.id)
            for atom in res.atoms():
                if atom.index in drop:
                    continue
                natom = new_top.addAtom(atom.name, atom.element, nres)
                old_to_new_atom[atom.index] = natom
                new_coords.append(coords_nm[atom.index])
                new_to_old.append(atom.index)
    for b in top.bonds():
        a1, a2 = b.atom1, b.atom2
        if a1.index in drop or a2.index in drop:
            continue
        new_top.addBond(old_to_new_atom[a1.index], old_to_new_atom[a2.index])
    return new_top, np.array(new_coords), new_to_old


def restrain_all_backbone(system, positions_nm, res_map, k):
    """Harmonic CustomExternalForce on every N/CA/C/O atom in every residue
    of BOTH chains. Groove-only restraint was tried first (2026-12-23) and
    still let the free peptide backbone drift catastrophically under
    minimization even though nothing should have moved it -- this script
    restrains everything so side-chain resampling is the only thing allowed
    to relax."""
    import openmm
    force = openmm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    force.addGlobalParameter("k", k)
    force.addPerParticleParameter("x0")
    force.addPerParticleParameter("y0")
    force.addPerParticleParameter("z0")
    n_restrained = 0
    for key, atoms in res_map.items():
        for name, idx in atoms.items():
            if name in BACKBONE_ATOMS:
                p = positions_nm[idx]
                force.addParticle(idx, [p[0], p[1], p[2]])
                n_restrained += 1
    system.addForce(force)
    return n_restrained


def resample_all_sidechains(positions_nm, res_map, sep_residues, base_seed, draw_index):
    """One resampled draw: every residue with a side chain gets a random
    CA-CB rotation; the modified (SEP) residue additionally gets its own
    OG-P-axis phosphate rotation. See module docstring for why this is a
    deliberately coarsened stand-in for a full chi1/chi2/chi3 rotamer tree.

    BUGFIX (2026-12-26): each residue gets its OWN independent RNG, seeded
    deterministically from (base_seed, draw_index, chain, resnum), instead
    of every residue sharing one sequentially-consumed stream. Ernest's own
    protocol requires matched seeds across cells being compared
    (CAR_energy_protocol.pdf: "We use the same 36 seeds in all four cells
    and calculate differences before rounding"), so that a per-draw
    difference is meaningful rather than comparing two independently noisy
    means. With a single shared stream, a residue that is ONLY resampled in
    SOME cells (a native or grafted SEP's extra phosphate rotation) consumes
    one extra random draw there, shifting every LATER residue's draw out of
    sync between cells from that point on -- and since the old rng object
    persisted across the whole n-resample loop, this divergence compounded
    across draws too, not just within one. Confirmed empirically on 7cir:
    with the old shared-stream design, comparing sep_residues=[379] against
    sep_residues=[] at the same seed diverged starting exactly at residue
    379 and propagated through every later peptide residue (380-385, the
    rest of the peptide chain) -- precisely the region any phospho-vs-
    dephospho comparison is about. Per-residue, per-draw independent seeding
    makes every OTHER residue's draw provably identical across cells,
    regardless of what any other residue does or how many draws came
    before."""
    out = positions_nm.copy()
    for key, atoms in res_map.items():
        residue_rng = np.random.default_rng([base_seed, draw_index, key[0], key[1]])
        resnum = key[1]
        out = resample_one_residue(out, atoms, residue_rng)
        if resnum in sep_residues:
            out = resample_phosphate(out, atoms, residue_rng)
    return out


def run_one_backbone(args, ff, app, unit, openmm):
    """Load one backbone (predicted sample or 'true'), restrain ALL backbone
    atoms on both chains, draw --n-resample side-chain resamplings, minimize
    each with implicit solvent, score each with interface_energy, report
    mean +/- SE. This is the method Ernest's slides describe (CAR_energy_
    protocol.pdf): the backbone is never asked to move, only side chains are
    resampled and relaxed, and the reported number is an average over many
    such relaxations, not a single minimization's energy."""
    ra = SP.Rec(args.id, args.arm)
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(args.id)
    n = ra.n_kept
    elem_dump = np.full(n, -1, dtype=np.int64)
    resname_dump = [None] * n
    reschain_dump = np.full(n, -1, dtype=np.int64)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    for si, di in enumerate(ra.remap):
        if di >= 0:
            elem_dump[di] = elem_src[si]
            resname_dump[di] = rn[atom_res[si]]
            reschain_dump[di] = atom_chain[si]
            resnum_dump[di] = atom_res[si]
    an_dump = [None] * n
    for si, di in enumerate(ra.remap):
        if di >= 0:
            an_dump[di] = ra.an[si]
    name_to_atomidx = {(int(resnum_dump[i]), an_dump[i]): i for i in range(n)}
    last_r_per_chain = {}
    for i in range(n):
        c = int(reschain_dump[i])
        last_r_per_chain[c] = max(last_r_per_chain.get(c, -1), int(resnum_dump[i]))
    sep_residues = sorted(set(r for i, r in enumerate(resnum_dump) if resname_dump[i] == "SEP"))

    top, coords_nm = build_positions_and_topology(
        ra, args.id, args.sample, app, elem_dump, resname_dump, reschain_dump, resnum_dump,
        an_dump, name_to_atomidx, last_r_per_chain, sep_residues)

    dephospho_resnum = getattr(args, "dephospho", None)
    phosphorylate_resnum = getattr(args, "phosphorylate", None)
    if dephospho_resnum is not None and phosphorylate_resnum is not None:
        raise ValueError("--dephospho and --phosphorylate are mutually exclusive")

    if dephospho_resnum is not None:
        if dephospho_resnum not in sep_residues:
            raise ValueError(f"--dephospho {dephospho_resnum} is not a SEP residue in this record "
                              f"(SEP residues here: {sep_residues})")
        full_resnum, full_reschain = full_topology_resnum_reschain(top, resnum_dump, reschain_dump)
        # walk top's own atoms directly for name/index -- an_dump is indexed
        # by ORIGINAL dump position, not topology atom.index, and those two
        # differ once any extra atom (SEP H's, an OXT) has been inserted
        # earlier in the structure; this is the exact same index-vs-position
        # mistake fixed above for resnum, now avoided here by never
        # consulting an_dump for an atom identified via a topology walk.
        drop_idx = [a.index for a in top.atoms()
                    if full_resnum[a.index] == dephospho_resnum and a.name in ("P", "O1P", "O2P", "O3P")]
        if len(drop_idx) != 4:
            raise RuntimeError(f"expected 4 phosphate atoms for resnum {dephospho_resnum}, found {len(drop_idx)}")
        target_res_index = next(r.index for r in top.residues()
                                 if any(a.index == drop_idx[0] for a in r.atoms()))
        top, coords_nm, new_to_old = dephosphorylate_by_index(
            top, coords_nm, drop_idx, {target_res_index: "SER"})
        resnum_dump = np.array([full_resnum[o] for o in new_to_old])
        reschain_dump = np.array([full_reschain[o] for o in new_to_old])
        sep_residues = [r for r in sep_residues if r != dephospho_resnum]
        n = len(new_to_old)
    elif phosphorylate_resnum is not None:
        if phosphorylate_resnum in sep_residues:
            raise ValueError(f"--phosphorylate {phosphorylate_resnum} is already a SEP residue in this "
                              f"record (SEP residues here: {sep_residues})")
        full_resnum, full_reschain = full_topology_resnum_reschain(top, resnum_dump, reschain_dump)
        target_res_index = next(r.index for r in top.residues()
                                 if any(full_resnum[a.index] == phosphorylate_resnum for a in r.atoms()))
        top, coords_nm, resnum_dump, reschain_dump = phosphorylate_by_index(
            top, coords_nm, full_resnum, full_reschain, phosphorylate_resnum,
            {target_res_index: "SEP"})
        sep_residues = sorted(sep_residues + [phosphorylate_resnum])
        n = len(coords_nm)

    # whether ANY SEP survives (native, or added by --phosphorylate; none,
    # natively or via --dephospho) decides whether FF_PHOSPHO is needed --
    # not dephospho_resnum specifically, so this generalizes to all three
    # mutation states without a growing nested ternary.
    ff = app.ForceField(FF_PROTEIN, FF_PHOSPHO) if sep_residues else app.ForceField(FF_PROTEIN)
    # BUGFIX (2026-12-28): Modeller.addHydrogens can hit an exact Vec3(0,0,0)
    # placement delta for a terminal amine's N-H (OpenMM's own internal
    # geometric-guess code, modeller.py's addHydrogens), causing
    # "ZeroDivisionError: 0.0 cannot be raised to a negative power" at
    # `delta *= 0.1*nanometer/norm(delta)`. Reproduced directly on 7dyn's own
    # "true" crystal coordinates: the crash is at beta-2m's N-terminal MET
    # amine, found via frame inspection to be an exact-zero coincidence in
    # THIS record's specific deposited geometry, unrelated to phosphorylation
    # (sep_residues has nothing to do with it -- both of 7dyn's SEP residues
    # matched their phosaa14SB template with zero missing hydrogens). A tiny
    # (1e-5 nm = 1e-4 A), fixed-seed jitter applied only to this Modeller's
    # own working copy breaks the exact symmetry without perturbing any
    # reported energy at a scale that matters (1e-5 nm is ~1000x smaller than
    # this project's restrain-k=5000 kJ/mol/nm^2 harmonic restraint's own
    # thermal width, and ~100x smaller than OpenMM's own single-precision
    # coordinate roundoff) -- confirmed to resolve the crash interactively
    # before being added here, not guessed.
    jitter_rng = np.random.RandomState(0)
    coords_nm = coords_nm + jitter_rng.normal(scale=1e-5, size=coords_nm.shape)
    modeller = app.Modeller(top, coords_nm * unit.nanometer)
    modeller.addHydrogens(ff)
    ff_system = (app.ForceField(FF_PROTEIN, FF_PHOSPHO, "implicit/obc2.xml") if sep_residues
                 else app.ForceField(FF_PROTEIN, "implicit/obc2.xml")) if args.implicit_solvent else ff
    res_map = build_full_residue_atom_map(top, modeller.topology, resnum_dump, reschain_dump)
    base_positions_nm = np.array(modeller.positions.value_in_unit(unit.nanometer))

    # peptide vs receptor (groove + b2m) residue groups, for interface_energy.
    # Identify the peptide chain as whichever chain index has the fewest
    # residues (matches score_phosbench.Rec.peptide_idx's own convention of
    # the short chain being the peptide).
    chain_res_count = {}
    for key in res_map:
        chain_res_count[key[0]] = chain_res_count.get(key[0], 0) + 1
    peptide_chain = min(chain_res_count, key=lambda c: chain_res_count[c])
    peptide_res_atoms = {k: v for k, v in res_map.items() if k[0] == peptide_chain}
    receptor_res_atoms = {k: v for k, v in res_map.items() if k[0] != peptide_chain}

    scores = []
    for draw in range(args.n_resample):
        system = ff_system.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff, constraints=None)
        restrain_all_backbone(system, base_positions_nm, res_map, args.restrain_k)
        resampled_nm = resample_all_sidechains(base_positions_nm, res_map, sep_residues, args.seed, draw)
        integrator = openmm.VerletIntegrator(1.0 * unit.femtosecond)
        context = openmm.Context(system, integrator)
        context.setPositions(resampled_nm * unit.nanometer)
        try:
            openmm.LocalEnergyMinimizer.minimize(context, maxIterations=500)
        except Exception as e:
            scores.append({"draw": draw, "error": str(e)})
            continue
        minimized_nm = np.array(
            context.getState(getPositions=True).getPositions().value_in_unit(unit.nanometer))
        nb = next(f for f in system.getForces() if f.__class__.__name__ == "NonbondedForce")
        nb_params = {}
        for i in range(system.getNumParticles()):
            q, sigma, eps = nb.getParticleParameters(i)
            nb_params[i] = (q.value_in_unit(unit.elementary_charge),
                            sigma.value_in_unit(unit.nanometer),
                            eps.value_in_unit(unit.kilojoule_per_mole))
        exclusions = build_exclusion_set(system)
        e = interface_energy(minimized_nm, nb_params, peptide_res_atoms, receptor_res_atoms, exclusions,
                              by_residue=getattr(args, "by_residue", False))
        e["draw"] = draw
        scores.append(e)
        del context, integrator, system

    ok = [s for s in scores if "total" in s]
    # A resampled draw occasionally lands in a severe clash that the
    # minimizer's iteration cap doesn't fully relax -- confirmed directly on
    # two separate 36-draw runs (7cir/true, SEP and its SER control): one
    # draw each time landed far outside the rest of that SAME draw's own
    # distribution (+7.6e7 when the other 35 were -3400 to -5800; +37,037
    # when the other 35 were -5448 to -2549) while every other draw agreed
    # tightly with its neighbours. A FIXED absolute threshold (tried first,
    # 1e5 kJ/mol) missed the second case -- +37,037 isn't six orders of
    # magnitude off anything, it's just the one value wildly inconsistent
    # with its own 35 neighbours. Flagged instead via a robust,
    # distribution-relative test: median absolute deviation, >10x (loose on
    # purpose: a real conformational outlier among side-chain draws can
    # legitimately be a few MAD out; a non-converged clash is categorically
    # different, not just a large draw). Flagged, not silently dropped --
    # same convention RESULT_openmm_energy_vs_rmsd.md used for minimizations
    # that failed outright.
    all_totals = [s["total"] for s in ok]
    if len(all_totals) >= 4:
        med = float(np.median(all_totals))
        mad = float(np.median(np.abs(np.array(all_totals) - med))) or 1.0
        nonconverged = [s for s in ok if abs(s["total"] - med) > 10 * mad]
    else:
        nonconverged = []
    converged = [s for s in ok if s not in nonconverged]
    totals = [s["total"] for s in converged]
    out = {
        "id": args.id, "sample": args.sample, "n_resample": args.n_resample,
        "n_ok": len(ok), "n_failed": len(scores) - len(ok),
        "n_nonconverged": len(nonconverged),
        "nonconverged_draws": [s["draw"] for s in nonconverged],
        "mean_total": float(np.mean(totals)) if totals else None,
        "se_total": float(np.std(totals, ddof=1) / np.sqrt(len(totals))) if len(totals) > 1 else None,
        "draws": scores,
    }
    if getattr(args, "by_residue", False) and converged:
        # mean lj/coulomb/total per receptor residue, across converged draws only
        # (same draw-quality gate as mean_total -- a non-converged clash's per-residue
        # numbers are just as untrustworthy as its total was).
        all_rkeys = set()
        for s in converged:
            all_rkeys.update(s.get("by_residue", {}).keys())
        by_res_mean = {}
        for rkey in sorted(all_rkeys):
            for field in ("lj_score", "coulomb", "total"):
                vals = [s["by_residue"].get(rkey, {}).get(field, 0.0) for s in converged]
                by_res_mean.setdefault(rkey, {})[field] = float(np.mean(vals))
        out["by_residue_mean"] = by_res_mean
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm", required=True)
    ap.add_argument("--id", required=True)
    ap.add_argument("--selfcheck", action="store_true",
                     help="run the salt-bridge sanity check and exit, before trusting any comparison")
    ap.add_argument("--by-residue", action="store_true",
                     help="also decompose the interface score by receptor residue (Ernest's step 6), "
                          "mean across converged draws under by_residue_mean in the output. Purely "
                          "additive -- interface_energy's existing totals are unaffected.")
    ap.add_argument("--sample", default="0", help="sample index, or 'true' for the crystal control")
    ap.add_argument("--dephospho", type=int, default=None,
                     help="resnum of a SEP residue to mutate to SER (phosphate stripped) before scoring, "
                          "for Ernest's paired phospho-vs-unphospho comparison on the same backbone")
    ap.add_argument("--phosphorylate", type=int, default=None,
                     help="resnum of a SER residue to mutate to SEP (phosphate grafted on, via a "
                          "geometric transplant of 7CIR's own real SEP379 local geometry) before "
                          "scoring, for Ernest's thermodynamic-cycle comparison across backbone "
                          "conformations (e.g. phosphorylating 7CIQ's native SER379). Mutually "
                          "exclusive with --dephospho.")
    ap.add_argument("--n-resample", type=int, default=36)
    ap.add_argument("--restrain-k", type=float, default=5000.0)
    ap.add_argument("--implicit-solvent", action="store_true", default=True)
    ap.add_argument("--no-implicit-solvent", dest="implicit_solvent", action="store_false")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.selfcheck:
        return selfcheck(args)

    import openmm
    import openmm.app as app
    import openmm.unit as unit
    ff = app.ForceField(FF_PROTEIN, FF_PHOSPHO)
    t0 = time.time()
    result = run_one_backbone(args, ff, app, unit, openmm)
    result["elapsed_s"] = time.time() - t0
    print(f"{args.id} sample={args.sample}: mean_total={result['mean_total']} "
          f"se={result['se_total']} n_ok={result['n_ok']}/{args.n_resample} "
          f"({result['elapsed_s']:.0f}s)")
    if args.out:
        with open(args.out, "w") as f:
            json.dump(result, f, indent=2)
        print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
