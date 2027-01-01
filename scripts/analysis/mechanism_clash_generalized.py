#!/usr/bin/env python3
"""Generalized, position-parameterized version of mechanism_clash_test.py.
Given a record that is genuinely phosphorylated at position `pos`, test whether
transplanting that phosphate's local geometry onto another record's own backbone
at the SAME position produces a clash -- generalizes the P6-specific RRFSRSPIRR
test to any family/position. Reuses the exact same CA-CB-OG local-frame transplant
method (unchanged), just not hardcoded to P6/P4_RES.
"""
import sys
import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402


def load_true(pid, arm):
    ra = SP.Rec(pid, arm)
    n = ra.n_kept
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(pid)
    resname_dump = [None] * n
    reschain_dump = np.full(n, -1, dtype=np.int64)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    resolved_dump = np.zeros(n, dtype=bool)
    an_dump = [None] * n
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            resname_dump[dump_i] = rn[atom_res[src_i]]
            reschain_dump[dump_i] = atom_chain[src_i]
            resnum_dump[dump_i] = atom_res[src_i]
            resolved_dump[dump_i] = ra.resolved[dump_i]
            an_dump[dump_i] = ra.an[src_i]

    chain_resnums = {}
    for i in range(n):
        chain_resnums.setdefault(int(reschain_dump[i]), set()).add(int(resnum_dump[i]))
    pep_chain = None
    for c, rs in chain_resnums.items():
        if 7 <= len(rs) <= 12:
            pep_chain = c
            break
    assert pep_chain is not None, "no peptide-sized chain found"
    pep_resnums_sorted = sorted(chain_resnums[pep_chain])
    pos_to_resnum = {pos_ + 1: rnum for pos_, rnum in enumerate(pep_resnums_sorted)}
    name_to_idx = {}
    for i in range(n):
        name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i
    return {
        "coords": ra.true, "resname_dump": resname_dump, "reschain_dump": reschain_dump,
        "resnum_dump": resnum_dump, "an_dump": an_dump, "pep_chain": pep_chain,
        "name_to_idx": name_to_idx, "pos_to_resnum": pos_to_resnum, "n": n,
        "resolved_dump": resolved_dump,
    }


def local_frame(ca, cb, og):
    x = og - cb
    x = x / np.linalg.norm(x)
    v = ca - cb
    v = v - np.dot(v, x) * x
    y = v / np.linalg.norm(v)
    z = np.cross(x, y)
    return og, x, y, z


def to_local(point, origin, x, y, z):
    dvec = point - origin
    return np.array([np.dot(dvec, x), np.dot(dvec, y), np.dot(dvec, z)])


def to_global(local_xyz, origin, x, y, z):
    return origin + local_xyz[0] * x + local_xyz[1] * y + local_xyz[2] * z


def get_phospho_local_geom(st, resnum):
    nti = st["name_to_idx"]
    ca, cb, og = (st["coords"][nti[(resnum, a)]] for a in ("CA", "CB", "OG"))
    p, o1, o2, o3 = (st["coords"][nti[(resnum, a)]] for a in ("P", "O1P", "O2P", "O3P"))
    origin, x, y, z = local_frame(ca, cb, og)
    return {n: to_local(v, origin, x, y, z) for n, v in
            zip(("P", "O1P", "O2P", "O3P"), (p, o1, o2, o3))}


def transplant_onto(st, resnum, local_geom):
    nti = st["name_to_idx"]
    ca, cb, og = (st["coords"][nti[(resnum, a)]] for a in ("CA", "CB", "OG"))
    origin, x, y, z = local_frame(ca, cb, og)
    return {name: to_global(local_geom[name], origin, x, y, z) for name in local_geom}


def clash_report(st, resnum, new_atoms):
    coords = st["coords"]
    resnum_dump = st["resnum_dump"]
    resolved_dump = st["resolved_dump"]
    reschain_dump = st["reschain_dump"]
    resname_dump = st["resname_dump"]
    an_dump = st["an_dump"]
    other_mask = (resnum_dump != resnum) & resolved_dump
    other_idx = np.where(other_mask)[0]
    other_coords = coords[other_mask]
    best = (1e9, None)
    contacts_25 = contacts_30 = 0
    for name, pos in new_atoms.items():
        d = np.linalg.norm(other_coords - pos, axis=1)
        dmin = d.min()
        contacts_25 += (d < 2.5).sum()
        contacts_30 += (d < 3.0).sum()
        if dmin < best[0]:
            closest_dump_i = other_idx[np.argmin(d)]
            best = (dmin, f"{name} <-> chain {reschain_dump[closest_dump_i]} "
                            f"{resname_dump[closest_dump_i]}{resnum_dump[closest_dump_i]} "
                            f"{an_dump[closest_dump_i]}")
    return best[0], contacts_25, contacts_30, best[1]


def run_family(label, arm, mod_pid, nomod_pids, pos):
    print(f"\n{'='*70}\n{label}: position {pos}, mod={mod_pid}, nomod={nomod_pids}, arm={arm}\n{'='*70}")
    st_mod = load_true(mod_pid, arm)
    resnum_mod = st_mod["pos_to_resnum"][pos]
    resname_mod = st_mod["resname_dump"][st_mod["name_to_idx"][(resnum_mod, "CA")]]
    print(f"{mod_pid}: residue {resnum_mod} at pos{pos} = {resname_mod}")
    geom = get_phospho_local_geom(st_mod, resnum_mod)

    # control: mod_pid's OWN real phosphate, in its own (backbone-adjusted) structure
    real_atoms = {n: st_mod["coords"][st_mod["name_to_idx"][(resnum_mod, n)]] for n in geom}
    d, c25, c30, who = clash_report(st_mod, resnum_mod, real_atoms)
    print(f"  [{mod_pid} REAL phosphate, its own backbone] min_dist={d:.3f} A  "
          f"<2.5A:{c25} <3.0A:{c30}  closest={who}")

    for nomod_pid in nomod_pids:
        st_nomod = load_true(nomod_pid, arm)
        resnum_nomod = st_nomod["pos_to_resnum"][pos]
        resname_nomod = st_nomod["resname_dump"][st_nomod["name_to_idx"][(resnum_nomod, "CA")]]
        hyp_atoms = transplant_onto(st_nomod, resnum_nomod, geom)
        d, c25, c30, who = clash_report(st_nomod, resnum_nomod, hyp_atoms)
        print(f"  [{nomod_pid} ({resname_nomod}) HYPOTHETICAL phosphate, unmoved backbone] "
              f"min_dist={d:.3f} A  <2.5A:{c25} <3.0A:{c30}  closest={who}")

        # scale control: nomod's own real (unmodified) OG alone
        og_atom = {"OG": st_nomod["coords"][st_nomod["name_to_idx"][(resnum_nomod, "OG")]]}
        d2, c25b, c30b, who2 = clash_report(st_nomod, resnum_nomod, og_atom)
        print(f"  [{nomod_pid} ({resname_nomod}) REAL unmodified OG alone, for scale] "
              f"min_dist={d2:.3f} A  <2.5A:{c25b} <3.0A:{c30b}  closest={who2}")

    # Ca displacement: does the backbone actually move between mod and (first) nomod?
    if nomod_pids:
        st0 = load_true(nomod_pids[0], arm)
        resnum0 = st0["pos_to_resnum"][pos]
        ca_mod = st_mod["coords"][st_mod["name_to_idx"][(resnum_mod, "CA")]]
        ca_nomod = st0["coords"][st0["name_to_idx"][(resnum0, "CA")]]
        print(f"  CA displacement {mod_pid} vs {nomod_pids[0]} at pos{pos}: "
              f"{np.linalg.norm(ca_mod - ca_nomod):.3f} A (NOTE: not frame-aligned, "
              f"raw crystal coords -- only meaningful if structures share a frame)")


ARM = "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214"

run_family("RRFSRSPIRR family, P6 (cross-check w/ an independently-sourced arm)",
           ARM, "7dyn", ["7cir", "7ciq"], 6)

run_family("RQASLSISV family, P4 (NEW generalization test)",
           ARM, "4nnx", ["4nny"], 4)
