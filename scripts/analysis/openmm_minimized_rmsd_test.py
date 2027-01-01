#!/usr/bin/env python3
"""Does OpenMM minimization itself move a sample CLOSER to the crystal truth?
Different question than openmm_energy_scan.py's: that tested whether energy
(pre- or post-min) correlates with a sample's PRE-EXISTING accuracy. This tests
whether the act of minimizing is a useful REFINEMENT step at all -- Ernest's own
approach, per Saif, 2026-12-23: minimize, get the resulting conformation, check
if THAT is closer to truth; if not, suspect the setup (missing atoms etc) before
concluding it's negative.

Tracks every atom by (chain, resnum, name) through addHydrogens (which may
reorder/insert atoms) rather than assuming positional order survives, then
superposes the groove (same convention as score_phosbench.Rec.fit_to_truth:
Kabsch on groove CA onto truth) both BEFORE and AFTER minimization, and reports
peptide CA RMSD-to-truth in both frames.
"""
import argparse
import json
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import FF_PROTEIN, FF_PHOSPHO, SEP_BONDS, build_metadata  # noqa: E402
from openmm_energy_scan import build_positions_and_topology  # noqa: E402

RESULT_TAG = "RESULT_JSON:"


def groove_ca_resnums(ra):
    """(resnum, dump_idx) for the groove chain's resolved CA atoms, mirroring
    score_phosbench.Rec.groove_idx() but keyed by resnum so we can re-find them
    post-minimization by identity rather than position."""
    got = ra._chain(False)
    if got is None:
        return []
    rn, ri = got
    out = []
    for k in range(min(rn, 180)):
        a = ra.atom_idx(ri + k, {"CA"})
        if "CA" in a and ra.resolved[a["CA"]]:
            out.append((int(ra.resnum_dump[a["CA"]]) if hasattr(ra, "resnum_dump") else ri + k,
                        a["CA"]))
    return out


def run_driver(args):
    """Loop over samples by invoking this script with --sample k in its OWN
    subprocess each time. OpenMM's CPU platform has been observed to hard-abort
    (core dump, not a catchable Python exception) on some inputs -- isolating
    each sample this way means one such crash can't take out the whole batch."""
    results = []
    for k in range(args.n):
        t0 = time.time()
        cmd = [sys.executable, "-I", __file__, "--arm", args.arm, "--id", args.id,
               "--sample", str(k)]
        if args.implicit_solvent:
            cmd.append("--implicit-solvent")
        if args.restrain_groove:
            cmd += ["--restrain-groove", "--restrain-k", str(args.restrain_k)]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=args.timeout)
        except subprocess.TimeoutExpired:
            dt = time.time() - t0
            results.append({"sample": k, "error": "TimeoutExpired", "seconds": dt})
            print(f"  [{args.id} #{k}] TIMEOUT ({dt:.1f}s)", flush=True)
            continue
        dt = time.time() - t0
        line = next((l for l in proc.stdout.splitlines() if l.startswith(RESULT_TAG)), None)
        if proc.returncode != 0 or line is None:
            tail = (proc.stdout + proc.stderr)[-500:]
            results.append({"sample": k, "error": f"subprocess rc={proc.returncode}: {tail}",
                             "seconds": dt})
            print(f"  [{args.id} #{k}] FAILED (subprocess rc={proc.returncode}) ({dt:.1f}s)",
                  flush=True)
            continue
        r = json.loads(line[len(RESULT_TAG):])
        results.append(r)
        if "error" in r:
            print(f"  [{args.id} #{k}] FAILED {r['error']} ({dt:.1f}s)", flush=True)
        else:
            print(f"  [{args.id} #{k}] pre={r['pre_rmsd']:.3f} post={r['post_rmsd']:.3f} "
                  f"{'IMPROVED' if r['improved'] else 'worse/same'} | "
                  f"noanchor pre={r['pre_rmsd_noanchor']:.3f} post={r['post_rmsd_noanchor']:.3f} "
                  f"{'IMPROVED' if r['improved_noanchor'] else 'worse/same'} "
                  f"(groove fit pre={r['pre_groove_fit']:.3f} post={r['post_groove_fit']:.3f}) "
                  f"({dt:.1f}s)", flush=True)

    with open(args.out, "w") as f:
        json.dump({"id": args.id, "arm": args.arm, "results": results}, f, indent=1)
    print(f"wrote {args.out}")
    n_ok = [r for r in results if "error" not in r]
    if n_ok:
        n_improved = sum(1 for r in n_ok if r["improved"])
        n_improved_na = sum(1 for r in n_ok if r["improved_noanchor"])
        print(f"SUMMARY: {n_improved}/{len(n_ok)} improved (full peptide), "
              f"{n_improved_na}/{len(n_ok)} improved (excluding P1 anchor), "
              f"mean pre={np.mean([r['pre_rmsd'] for r in n_ok]):.3f} "
              f"mean post={np.mean([r['post_rmsd'] for r in n_ok]):.3f} "
              f"mean pre_noanchor={np.mean([r['pre_rmsd_noanchor'] for r in n_ok]):.3f} "
              f"mean post_noanchor={np.mean([r['post_rmsd_noanchor'] for r in n_ok]):.3f}")
    n_bad = [r for r in results if "error" in r]
    if n_bad:
        print(f"{len(n_bad)}/{len(results)} samples failed/crashed/timed out")
    return 0


def run_one_sample(args):
    """Process exactly one sample and print a RESULT_JSON line. Run as its own
    subprocess by run_driver so a native-level OpenMM abort can't kill the batch."""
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

    # groove CA dump-indices (score_phosbench convention) and peptide CA dump-indices
    groove_idx = ra.groove_idx()
    peptide_idx = ra.peptide_idx()
    print(f"groove CA: {len(groove_idx)}  peptide CA: {len(peptide_idx)}")
    if len(groove_idx) < 120:
        print("!! not enough groove CA, aborting")
        return 1

    # P1, the peptide's N-terminal anchor residue, sits in the groove's A-pocket
    # -- a known, extremely tight, separate biological constraint. Confirmed
    # this session (sample 0, 7cir): with the groove restrained, P1's CA moved
    # 36 A under minimization (vs 3-7 A for every other peptide residue) --
    # that pocket's own clash dominates and swamps any P6-region signal, so we
    # report the peptide RMSD both with and without P1 rather than silently
    # drop it or silently leave it in.
    anchor_resnum = min(int(resnum_dump[i]) for i in peptide_idx)
    peptide_idx_noanchor = [i for i in peptide_idx if int(resnum_dump[i]) != anchor_resnum]

    # identity keys for groove/peptide CA, so we can re-locate them in the
    # OpenMM topology post-addHydrogens regardless of reordering
    groove_keys = [(int(reschain_dump[i]), int(resnum_dump[i]), an_dump[i]) for i in groove_idx]
    peptide_keys = [(int(reschain_dump[i]), int(resnum_dump[i]), an_dump[i]) for i in peptide_idx]

    ff_args = [FF_PROTEIN, FF_PHOSPHO]
    if args.implicit_solvent:
        ff_args.append("implicit/obc2.xml")
    ff = app.ForceField(*ff_args)
    k = args.sample if args.sample == "true" else int(args.sample)  # int sample index, or the literal string "true" -- a
    # control supported directly by the project's own build_positions_and_topology:
    # feed the crystal truth coordinates themselves through the identical
    # pipeline, to check the forcefield/solvent/restraint combo doesn't just
    # move ANY input away from truth (a sanity check Ernest's own caution --
    # "you may be doing this whole thing wrong" -- calls for before trusting
    # a negative result on the real samples).
    t0 = time.time()
    try:
        top, coords_nm = build_positions_and_topology(
            ra, args.id, k, app, elem_dump, resname_dump, reschain_dump, resnum_dump,
            an_dump, name_to_atomidx, last_r_per_chain, sep_residues)
        positions_pre = coords_nm * unit.nanometer

        if k == "true":
            # trivially zero by construction -- frame is truth's own frame
            pre_rmsd = 0.0
            pre_rmsd_noanchor = 0.0
            fit_pre = 0.0
        else:
            # PRE-minimization: groove-align these ORIGINAL coords onto truth,
            # measure peptide CA RMSD -- should match the known pep_rmsd closely
            # (same groove-fit convention as score_phosbench.Rec.fit_to_truth).
            pred_xyz_A = coords_nm[:n] * 10.0  # nm -> Angstrom, original dump atoms only
            T_pre, fit_pre, err = SP.fit_to_truth(ra, k)
            if err:
                raise RuntimeError(f"fit_to_truth failed: {err}")
            pre_pep = T_pre(pred_xyz_A[peptide_idx])
            pre_rmsd = SP.rmsd(pre_pep, ra.true[peptide_idx])
            pre_rmsd_noanchor = SP.rmsd(T_pre(pred_xyz_A[peptide_idx_noanchor]), ra.true[peptide_idx_noanchor])

        modeller = app.Modeller(top, positions_pre)
        modeller.addHydrogens(ff)

        # Identity by POSITION (nth chain, nth residue within it, atom name) --
        # not by residue.id, which OpenMM auto-assigns as sequential count-in-
        # chain (1,2,3...) when build_positions_and_topology doesn't pass one,
        # NOT the true biological resnum -- confirmed by inspection before this
        # was trusted. Positional order is what addHydrogens actually preserves
        # (same residues, same chain order, just more atoms per residue). Built
        # BEFORE createSystem/restraints too: the restraint must address atoms
        # by their POST-addHydrogens particle index, which can differ from the
        # original dump index i once addHydrogens inserts atoms mid-residue --
        # using i directly there would restrain the wrong atoms.
        pre_pos_key = {}
        for ci, chain in enumerate(top.chains()):
            for ri, res in enumerate(chain.residues()):
                for atom in res.atoms():
                    pre_pos_key[atom.index] = (ci, ri, atom.name)
        groove_poskeys = [pre_pos_key[i] for i in groove_idx]
        peptide_poskeys = [pre_pos_key[i] for i in peptide_idx]

        post_key_to_idx = {}
        for ci, chain in enumerate(modeller.topology.chains()):
            for ri, res in enumerate(chain.residues()):
                for atom in res.atoms():
                    post_key_to_idx[(ci, ri, atom.name)] = atom.index

        system = ff.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff, constraints=None)

        if args.restrain_groove:
            # Anchor the groove's BACKBONE only (N,CA,C,O), so it can't drift and
            # corrupt the truth-frame superposition -- confirmed necessary this
            # session: free minimization (even with solvent) moved the groove by
            # ~0.87 A (fit residual), enough to swamp any real peptide signal.
            # Side chains (including any phosphate) and the whole peptide/B2M
            # stay free to relax, so a real local conformational response is
            # still visible.
            groove_resnums = set(int(resnum_dump[i]) for i in groove_idx)
            groove_chain = int(reschain_dump[groove_idx[0]])
            restraint = openmm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
            restraint.addGlobalParameter("k", args.restrain_k * unit.kilojoule_per_mole / unit.nanometer**2)
            restraint.addPerParticleParameter("x0")
            restraint.addPerParticleParameter("y0")
            restraint.addPerParticleParameter("z0")
            n_restrained = 0
            for i in range(n):
                if (int(reschain_dump[i]) == groove_chain and int(resnum_dump[i]) in groove_resnums
                        and an_dump[i] in ("N", "CA", "C", "O")):
                    post_idx = post_key_to_idx[pre_pos_key[i]]
                    x0, y0, z0 = coords_nm[i]
                    restraint.addParticle(post_idx, [x0, y0, z0])
                    n_restrained += 1
            system.addForce(restraint)

        integrator = openmm.VerletIntegrator(1.0 * unit.femtosecond)
        context = openmm.Context(system, integrator)
        context.setPositions(modeller.positions)
        openmm.LocalEnergyMinimizer.minimize(context, maxIterations=2000)
        state = context.getState(getPositions=True)
        post_pos_A = np.array(state.getPositions().value_in_unit(unit.angstrom))

        def lookup_post(keys):
            out = []
            for key in keys:
                idx = post_key_to_idx.get(key)
                if idx is None:
                    raise KeyError(f"atom {key} missing after addHydrogens")
                out.append(post_pos_A[idx])
            return np.array(out)

        post_groove_xyz = lookup_post(groove_poskeys)
        post_pep_xyz = lookup_post(peptide_poskeys)
        T_post = SP.kabsch(post_groove_xyz, ra.true[groove_idx])
        post_fit = SP.rmsd(T_post(post_groove_xyz), ra.true[groove_idx])
        post_pep_aligned = T_post(post_pep_xyz)
        post_rmsd = SP.rmsd(post_pep_aligned, ra.true[peptide_idx])
        noanchor_mask = [resnum_dump[i] != anchor_resnum for i in peptide_idx]
        post_rmsd_noanchor = SP.rmsd(post_pep_aligned[noanchor_mask], ra.true[peptide_idx][noanchor_mask])

        dt = time.time() - t0
        improved = post_rmsd < pre_rmsd
        improved_noanchor = post_rmsd_noanchor < pre_rmsd_noanchor
        r = {"sample": k, "pre_rmsd": pre_rmsd, "post_rmsd": post_rmsd,
             "pre_rmsd_noanchor": pre_rmsd_noanchor, "post_rmsd_noanchor": post_rmsd_noanchor,
             "pre_groove_fit": fit_pre, "post_groove_fit": post_fit,
             "improved": improved, "improved_noanchor": improved_noanchor, "seconds": dt}
        print(RESULT_TAG + json.dumps(r), flush=True)
    except Exception as exc:
        dt = time.time() - t0
        r = {"sample": k, "error": f"{type(exc).__name__}: {exc}", "seconds": dt}
        print(RESULT_TAG + json.dumps(r), flush=True)
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True)
    ap.add_argument("--id", required=True)
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--out")
    ap.add_argument("--sample", type=str, default=None,
                     help="process only this one sample index (int), or the literal string "
                          "'true' for the crystal-truth control, and print RESULT_JSON "
                          "(internal, used by subprocess isolation)")
    ap.add_argument("--implicit-solvent", action="store_true")
    ap.add_argument("--restrain-groove", action="store_true",
                     help="harmonically restrain the groove chain's backbone (N,CA,C,O) to its "
                          "starting position, so it anchors the reference frame instead of "
                          "drifting; peptide and side chains are left free to relax")
    ap.add_argument("--restrain-k", type=float, default=5000.0, help="kJ/mol/nm^2")
    ap.add_argument("--timeout", type=float, default=600.0)
    args = ap.parse_args()

    if args.sample is not None:
        return run_one_sample(args)
    if not args.out:
        print("--out is required in driver mode")
        return 2
    return run_driver(args)


if __name__ == "__main__":
    raise SystemExit(main())
