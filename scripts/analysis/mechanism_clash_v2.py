#!/usr/bin/env python3
"""Generalized, position-parameterized clash mechanism test, v2.
Supports two donor conventions, since not every family offers both:
  - SAME-PEPTIDE donor: borrow a real phosphoserine's local geometry from a
    DIFFERENT, already-phosphorylated position in the SAME structure (the
    original 7CIR P4->P6 test's convention). Needs a structure with 2+ real
    phosphosites.
  - CROSS-STRUCTURE donor: borrow from a real phosphoserine in ANY structure
    (different peptide, different protein context) and test it at the
    position of interest elsewhere. The only option when a family has just
    one phosphosite (e.g. 4NNX/4NNY, P4 only).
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
            an_dump[dump_i] = ra.an[src_i]
    for dump_i in range(n):
        resolved_dump[dump_i] = ra.resolved[dump_i]  # dump-indexed, not source-indexed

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


def donor_geom(arm, donor_pid, donor_pos):
    st = load_true(donor_pid, arm)
    resnum = st["pos_to_resnum"][donor_pos]
    resname = st["resname_dump"][st["name_to_idx"][(resnum, "CA")]]
    assert resname == "SEP", f"{donor_pid} pos{donor_pos} is {resname}, not a real SEP donor"
    return get_phospho_local_geom(st, resnum)


def test_site(arm, target_pid, target_pos, geom, geom_label):
    st = load_true(target_pid, arm)
    resnum = st["pos_to_resnum"][target_pos]
    resname = st["resname_dump"][st["name_to_idx"][(resnum, "CA")]]
    hyp = transplant_onto(st, resnum, geom)
    d, c25, c30, who = clash_report(st, resnum, hyp)
    print(f"  [{target_pid} ({resname}) pos{target_pos}, donor={geom_label}] "
          f"min_dist={d:.3f} A  <2.5A:{c25} <3.0A:{c30}  closest={who}")

    if resname == "SEP":  # this IS the real phospho state -- also show its own real clash
        real_atoms = {n: st["coords"][st["name_to_idx"][(resnum, n)]] for n in geom}
        d2, c25b, c30b, who2 = clash_report(st, resnum, real_atoms)
        print(f"  [{target_pid} REAL own SEP at pos{target_pos}] "
              f"min_dist={d2:.3f} A  <2.5A:{c25b} <3.0A:{c30b}  closest={who2}")
    else:
        og = {"OG": st["coords"][st["name_to_idx"][(resnum, "OG")]]}
        d2, c25b, c30b, who2 = clash_report(st, resnum, og)
        print(f"  [{target_pid} REAL unmodified OG alone at pos{target_pos}, for scale] "
              f"min_dist={d2:.3f} A  <2.5A:{c25b} <3.0A:{c30b}  closest={who2}")


ARM = "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214"
ARM_7CIQ = "runs/eval_val99/pb_off"

print("="*70)
print("RRFSRSPIRR family, P6 -- REPRODUCE the original convention (same-peptide donor)")
print("="*70)
g_same = donor_geom(ARM, "7cir", 4)  # 7cir's OWN real P4, same convention as original report
for pid in ("7cir", "7ciq"):
    a = ARM_7CIQ if pid == "7ciq" else ARM
    test_site(a, pid, 6, g_same, "7cir's-own-P4 (same-peptide, matches original report)")

print("\n" + "="*70)
print("RRFSRSPIRR family, P6 -- CROSS-STRUCTURE donor robustness check")
print("="*70)
g_cross = donor_geom(ARM, "7dyn", 6)  # 7dyn's OWN real P6 (different structure than 7cir)
for pid in ("7cir", "7ciq"):
    a = ARM_7CIQ if pid == "7ciq" else ARM
    test_site(a, pid, 6, g_cross, "7dyn's-own-P6 (cross-structure)")
test_site(ARM, "7dyn", 6, g_cross, "7dyn's-own-P6 (self, sanity: should match real)")

print("\n" + "="*70)
print("RQASLSISV family, P4 -- generalization test (cross-structure donor only; single phosphosite)")
print("="*70)
for donor_pid, donor_pos, donor_label in [("7cir", 4, "7cir's-own-P4"), ("7dyn", 6, "7dyn's-own-P6")]:
    g = donor_geom(ARM, donor_pid, donor_pos)
    test_site(ARM, "4nny", 4, g, donor_label)
    test_site(ARM, "4nnx", 4, g, donor_label)
