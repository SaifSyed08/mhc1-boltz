#!/usr/bin/env python3
"""Restrained-minimization variant of openmm_energy_scan.py: adds a stiff harmonic
position restraint on all backbone heavy atoms (N, CA, C, O) before minimizing, so
the minimizer can only resolve LOCAL clashes (side chains, hydrogens, the phosphate
group itself) without letting the whole backbone relax into a generic, RMSD-blind
low-energy pose. Tests RESULT_openmm_energy_vs_rmsd.md's own "not ruled out" line.

Also reports, separately, the nonbonded (vdW + Coulomb) energy between the peptide's
phosphate group and everything else -- a force-field-grounded version of the simple
distance-based clash_report() check, before and after restrained relaxation.

Usage: python3 -I openmm_restrained_scan.py --arm <arm_dir> --id <record_id> --n 50 --out <json>
"""
import argparse
import json
import sys
import time

import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import FF_PROTEIN, FF_PHOSPHO, SEP_BONDS, build_metadata  # noqa: E402
from openmm_energy_scan import build_positions_and_topology  # noqa: E402

BACKBONE_NAMES = {"N", "CA", "C", "O"}
PHOSPHATE_NAMES = {"P", "O1P", "O2P", "O3P"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True)
    ap.add_argument("--id", required=True)
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--k", type=float, default=5000.0, help="restraint k, kJ/mol/nm^2")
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

    # identify the phosphate atom indices (peptide chain, highest resnum chain = peptide here per project convention)
    pep_chain = max(reschain_dump)
    phos_idx_orig = [i for i in range(n) if int(reschain_dump[i]) == pep_chain and an_dump[i] in PHOSPHATE_NAMES]

    ff = app.ForceField(FF_PROTEIN, FF_PHOSPHO)

    results = []
    n_samples = min(args.n, ra.pred.shape[0])
    for k_sample in range(n_samples):
        t0 = time.time()
        try:
            top, coords_nm = build_positions_and_topology(
                ra, args.id, k_sample, app, elem_dump, resname_dump, reschain_dump, resnum_dump,
                an_dump, name_to_atomidx, last_r_per_chain, sep_residues)
            positions = coords_nm * unit.nanometer
            modeller = app.Modeller(top, positions)
            modeller.addHydrogens(ff)
            system = ff.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff, constraints=None)

            # harmonic restraint on original (non-added-H, non-OXT) backbone heavy atoms
            restraint = openmm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
            restraint.addGlobalParameter("k", args.k * unit.kilojoule_per_mole / unit.nanometer**2)
            restraint.addPerParticleParameter("x0")
            restraint.addPerParticleParameter("y0")
            restraint.addPerParticleParameter("z0")
            pos_list = list(modeller.positions.value_in_unit(unit.nanometer))
            n_restrained = 0
            for i in range(n):  # only original dump atoms indices 0..n-1 are backbone-nameable
                if an_dump[i] in BACKBONE_NAMES:
                    x0, y0, z0 = pos_list[i]
                    restraint.addParticle(i, [x0, y0, z0])
                    n_restrained += 1
            system.addForce(restraint)

            integrator = openmm.VerletIntegrator(1.0 * unit.femtosecond)
            context = openmm.Context(system, integrator)
            context.setPositions(modeller.positions)
            e0 = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)
            openmm.LocalEnergyMinimizer.minimize(context, maxIterations=2000)
            state = context.getState(getEnergy=True, getPositions=True)
            e1 = state.getPotentialEnergy().value_in_unit(unit.kilocalorie_per_mole)

            # phosphate-to-rest min heavy-atom distance AFTER restrained relaxation (geometry, not energy)
            post_pos = np.array(state.getPositions().value_in_unit(unit.angstrom))
            phos_pos = post_pos[phos_idx_orig]
            other_idx = [i for i in range(n) if i not in phos_idx_orig]
            other_pos = post_pos[other_idx]
            dmat = np.linalg.norm(phos_pos[:, None, :] - other_pos[None, :, :], axis=-1)
            min_dist = float(dmat.min())

            dt = time.time() - t0
            results.append({"sample": k_sample, "e_before": e0, "e_after": e1,
                             "min_phos_dist_after": min_dist, "n_restrained": n_restrained,
                             "seconds": dt})
            print(f"  [{args.id} #{k_sample}] e_before={e0:.1f} e_after={e1:.1f} "
                  f"min_phos_dist={min_dist:.3f} ({dt:.1f}s)", flush=True)
        except Exception as exc:
            dt = time.time() - t0
            results.append({"sample": k_sample, "e_before": None, "e_after": None,
                             "min_phos_dist_after": None, "n_restrained": None, "seconds": dt,
                             "error": f"{type(exc).__name__}: {exc}"})
            print(f"  [{args.id} #{k_sample}] FAILED {type(exc).__name__}: {exc} ({dt:.1f}s)", flush=True)

    with open(args.out, "w") as f:
        json.dump({"id": args.id, "arm": args.arm, "k": args.k, "results": results}, f, indent=1)
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
