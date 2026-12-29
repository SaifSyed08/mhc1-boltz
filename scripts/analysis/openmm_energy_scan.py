#!/usr/bin/env python3
"""Minimize every sample of a record's pool with OpenMM and report energy vs RMSD-to-
truth, to test whether post-minimization energy could help select the right
conformation. Reuses openmm_minimize.py's exact, already-validated per-sample pipeline
(topology build, OXT/SEP-H placement, hydrogenation, minimization) in a loop, run
on a compute node (NOT the login node -- a single minimization there failed outright
with "cannot allocate memory for thread-local data", a login-node resource limit, not
a script bug: confirmed by the same call succeeding minutes earlier in an isolated test).

Usage:
    python3 -I scripts/analysis/openmm_energy_scan.py --arm <arm_dir> --id <record_id> \
        --n <num samples, default 50> --out <json path>
"""
import argparse
import json
import sys
import time

import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import (  # noqa: E402
    FF_PROTEIN, FF_PHOSPHO, SEP_BONDS, trigonal_h, tetra_h_one, tetra_h_two,
    build_metadata,
)


def build_positions_and_topology(ra, record_id, sample, app, elem_dump, resname_dump,
                                  reschain_dump, resnum_dump, an_dump, name_to_atomidx,
                                  last_r_per_chain, sep_residues):
    """One sample's full topology + positions, mirroring openmm_minimize.main() exactly."""
    n = ra.n_kept
    if sample == "true":
        coords = ra.true
    else:
        # BUGFIX (2026-12-25): openmm_interface_score.py passes args.sample
        # straight through as a string (argparse default); int() matches
        # openmm_minimize.py's own inline copy of this same branch.
        coords = ra.pred[int(sample)]
    coords_nm = coords * 0.1

    # BUGFIX (2026-12-28): an atom the crystal never resolved (ra.resolved[i]
    # False) still has SOME placeholder coordinate in ra.true -- for 7dyn's
    # own beta-2m N-terminal MET this is a degenerate one, all 8 heavy atoms
    # collapsed onto the identical point, confirmed directly via
    # cKDTree.query_pairs. Built into a topology unfiltered, Modeller.
    # addHydrogens() either crashes (ZeroDivisionError on an exact-zero
    # placement vector) or, past that, every single minimization fails with
    # "Particle coordinate is NaN" (confirmed: job 3720504, n_ok=0/24 on
    # every leg). ra.resolved is only meaningful for the true crystal
    # (predicted samples always have SOME coordinate for every atom, by
    # construction), so this only ever activates for sample == "true".
    if sample == "true":
        resolved = ra.resolved
        resolved_by_resnum = {}
        for i in range(n):
            key = (int(reschain_dump[i]), int(resnum_dump[i]))
            resolved_by_resnum.setdefault(key, []).append(bool(resolved[i]))
        fully_dropped = {k for k, v in resolved_by_resnum.items() if not any(v)}
        partially_dropped = {k for k, v in resolved_by_resnum.items()
                              if any(v) and not all(v)}
        if partially_dropped:
            raise RuntimeError(
                f"{record_id}: residue(s) {sorted(partially_dropped)} are "
                f"PARTIALLY unresolved (some but not all atoms) -- this "
                f"filter only handles a residue unresolved in full, fix "
                f"needed before proceeding")
        for c, r in fully_dropped:
            present = sorted(rr for (cc, rr) in resolved_by_resnum if cc == c and (cc, rr) not in fully_dropped)
            if present and min(present) < r < max(present):
                raise RuntimeError(
                    f"{record_id}: resnum {r} in chain {c} is entirely "
                    f"unresolved and sits BETWEEN kept residues {min(present)} "
                    f"and {max(present)} -- dropping it would let "
                    f"createStandardBonds() wrongly bond across the gap as if "
                    f"adjacent; needs an explicit chain break, not a silent skip")
    else:
        resolved = np.ones(n, dtype=bool)

    top = app.Topology()
    chain_objs, residue_objs = {}, {}
    atom_objs = [None] * n
    for i in range(n):
        if not resolved[i]:
            continue
        c = int(reschain_dump[i])
        if c not in chain_objs:
            chain_objs[c] = top.addChain(id=str(c))
        r = int(resnum_dump[i])
        if r not in residue_objs:
            residue_objs[r] = top.addResidue(resname_dump[i], chain_objs[c])

    # BUGFIX (2026-12-24): positions must be appended in the EXACT SAME order
    # atoms are added to the topology. The previous code built a separate
    # `extra_coords` list for SEP's H's and each chain's OXT, then
    # np.vstack([coords_nm] + extra_coords) stuck all of them at the very END
    # of the position array -- but the topology inserts each extra atom
    # INLINE, immediately after its owning residue's last dump atom (required,
    # since Topology needs each residue's atoms added contiguously). From the
    # first extra atom onward (the long heavy chain's own OXT, right after its
    # last residue), every later topology atom index was off by the number of
    # extra atoms inserted so far, so every atom from that point on (all of
    # beta-2-microglobulin, all of the peptide) received ANOTHER atom's
    # position. Confirmed directly: before this fix, feeding the true crystal
    # structure through this function produced a HarmonicBondForce energy of
    # +4.8e7 kJ/mol pre-minimization (559/6295 bonds >0.5 A from their ideal
    # length, some by 30-55 A) -- not real strain, a bookkeeping bug. Fixed by
    # building one position list, appended to at the same call site as each
    # top.addAtom(), so row order always matches atom-insertion order.
    all_coords_list = []
    for i in range(n):
        if not resolved[i]:
            continue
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
                h_pos = trigonal_h(n_pos, [ca_pos, c_pos], 0.101)
            ha_pos = tetra_h_one(ca_pos, [n_pos, c_pos, cb_pos], 0.109)
            hb2_pos, hb3_pos = tetra_h_two(cb_pos, [ca_pos, coords_nm[byname["OG"]]], 0.109)
            h_parent = {"H": "N", "HA": "CA", "HB2": "CB", "HB3": "CB"}
            for name, pos in [("H", h_pos), ("HA", ha_pos), ("HB2", hb2_pos), ("HB3", hb3_pos)]:
                h_atom = top.addAtom(name, app.Element.getByAtomicNumber(1), residue_objs[r])
                top.addBond(atom_objs[byname[h_parent[name]]], h_atom)
                all_coords_list.append(pos)
        if r == last_r_per_chain[c]:
            c_i = name_to_atomidx.get((r, "C"))
            ca_i = name_to_atomidx.get((r, "CA"))
            o_i = name_to_atomidx.get((r, "O"))
            oxt_pos = trigonal_h(coords_nm[c_i], [coords_nm[ca_i], coords_nm[o_i]], 0.125)
            oxt_atom = top.addAtom("OXT", app.Element.getByAtomicNumber(8), residue_objs[r])
            top.addBond(atom_objs[c_i], oxt_atom)
            all_coords_list.append(oxt_pos)

    top.createStandardBonds()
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

    all_coords_nm = np.array(all_coords_list)
    return top, all_coords_nm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True)
    ap.add_argument("--id", required=True)
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--out", required=True)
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
    assert (elem_dump >= 0).all()
    assert len(ra.an) == len(elem_src)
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
        raise NotImplementedError(f"unhandled modified residue(s) {other_mod}")

    ff = app.ForceField(FF_PROTEIN, FF_PHOSPHO)  # built once, reused every sample

    results = []
    n_samples = min(args.n, ra.pred.shape[0])
    for k in range(n_samples):
        t0 = time.time()
        try:
            top, coords_nm = build_positions_and_topology(
                ra, args.id, k, app, elem_dump, resname_dump, reschain_dump, resnum_dump,
                an_dump, name_to_atomidx, last_r_per_chain, sep_residues)
            positions = coords_nm * unit.nanometer
            modeller = app.Modeller(top, positions)
            modeller.addHydrogens(ff)
            system = ff.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff,
                                      constraints=None)
            integrator = openmm.VerletIntegrator(1.0 * unit.femtosecond)
            context = openmm.Context(system, integrator)
            context.setPositions(modeller.positions)
            e0 = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
                unit.kilocalorie_per_mole)
            openmm.LocalEnergyMinimizer.minimize(context, maxIterations=2000)
            e1 = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
                unit.kilocalorie_per_mole)
            dt = time.time() - t0
            results.append({"sample": k, "e_before": e0, "e_after": e1, "seconds": dt})
            print(f"  [{args.id} #{k}] e_before={e0:.1f} e_after={e1:.1f} ({dt:.1f}s)", flush=True)
        except Exception as exc:
            dt = time.time() - t0
            results.append({"sample": k, "e_before": None, "e_after": None, "seconds": dt,
                             "error": f"{type(exc).__name__}: {exc}"})
            print(f"  [{args.id} #{k}] FAILED {type(exc).__name__}: {exc} ({dt:.1f}s)", flush=True)

    with open(args.out, "w") as f:
        json.dump({"id": args.id, "arm": args.arm, "results": results}, f, indent=1)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
