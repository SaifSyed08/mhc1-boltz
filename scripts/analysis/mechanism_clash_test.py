#!/usr/bin/env python3
"""Direct atom-level test of WHY P6 (Ser6->SEP6) moves when it gets phosphorylated,
using only crystal TRUTH structures (7CIR: P4-only phospho, real Ser6; 7DYN: P4+P6
phospho, real SEP6) -- no Boltz samples, no ensemble selection, sidesteps everything
negative found earlier today.

Method: transplant 7CIR's OWN real P4 phosphate's exact local internal geometry (bond
lengths/angles, taken from the real OG4-P4-O1P4/O2P4/O3P4 positions, same molecule) onto
residue 6's local frame in 7CIR's TRUE, UNMOVED backbone -- i.e. "what if P6 got
phosphorylated but the peptide backbone/sidechain stayed exactly where it is in the
P4-only state?" Then measure whether that hypothetical phosphate clashes with the real
MHC groove / peptide atoms around it. If severe clashes appear that don't exist for
7DYN's REAL (already-moved) P6 phosphate, that's direct atom-level evidence the move is
forced by lack of room, not incidental.

Sanity check included: apply the same transplant method using 7DYN's OWN P4 donor
geometry onto 7DYN's OWN residue-6 frame, and compare to 7DYN's REAL P6 position. If the
method is sound this should land reasonably close to the real phosphate (same molecule,
same global fold) -- validating the transplant before trusting its use on 7CIR.

Audited 2026-12-22 (independent agent + self-check): core clash finding CONFIRMED and
strengthened by a full 360deg oxygen-rotamer sweep (see rotamer_sweep_check.py) -- no
rotation clears the clash for 7CIR or 7CIQ. Two bugs the audit found and this version
fixes: (1) ARM below only has 7cir/7dyn dumps, so a 7ciq lookup against it fails outright;
7CIQ's dump has to come from a DIFFERENT arm (`ARM_7CIQ` below) -- confirmed its `ra.true`
coordinates are bit-identical (max diff 0.0) across every arm checked, so this is not a
"pick the arm that gives the answer you want" move, just picking an arm that HAS the
record. (2) `clash_report` did not check the `resolved` mask, so an unresolved
(placeholder-coordinate) atom could silently sit in the comparison set; now filtered out.
Also: the audit found the specific "clashes with ILE65/LYS69" attribution is
rotamer-dependent (the tightest contact partner changes with oxygen orientation, and
sometimes lands on the peptide's own side chains instead) -- the ROOM problem is real and
rotamer-independent, the NAMED PARTNER is not. Report this honestly, not the named-residue
version.
"""
import sys

import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402

P4_RES, P6_RES = 4, 6  # 1-indexed peptide positions, per RRFSRSPIRR: R R F S R S P I R R
ARM = "runs/eval_val99/conf_real_20261216"  # has 7cir, 7dyn
ARM_7CIQ = "runs/eval_val99/pb_off"  # 7cir/7dyn have no 7ciq dump; this arm does, and its
# ra.true for 7ciq was confirmed bit-identical (max diff 0.0) to every other arm checked
# that also carries a 7ciq dump -- truth coordinates don't vary by arm, only which records
# got dumped does.


def load_true(pid, arm=None):
    ra = SP.Rec(pid, arm or ARM)
    n = ra.n_kept
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(pid)
    resname_dump = [None] * n
    reschain_dump = np.full(n, -1, dtype=np.int64)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    resolved_dump = np.zeros(n, dtype=bool)
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            resname_dump[dump_i] = rn[atom_res[src_i]]
            reschain_dump[dump_i] = atom_chain[src_i]
            resnum_dump[dump_i] = atom_res[src_i]
            resolved_dump[dump_i] = ra.resolved[src_i]
    an_dump = [None] * n
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            an_dump[dump_i] = ra.an[src_i]

    chain_resnums = {}
    for i in range(n):
        chain_resnums.setdefault(int(reschain_dump[i]), set()).add(int(resnum_dump[i]))
    pep_chain = None
    for c, rs in chain_resnums.items():
        if 8 <= len(rs) <= 12:
            pep_chain = c
            break
    assert pep_chain is not None

    pep_resnums_sorted = sorted(chain_resnums[pep_chain])
    # map 1-indexed peptide position -> actual resnum in the dump
    pos_to_resnum = {pos + 1: rnum for pos, rnum in enumerate(pep_resnums_sorted)}

    name_to_idx = {}
    for i in range(n):
        name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i

    coords = ra.true  # (n, 3) Angstrom
    return {
        "coords": coords, "resname_dump": resname_dump, "reschain_dump": reschain_dump,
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
    ca = st["coords"][nti[(resnum, "CA")]]
    cb = st["coords"][nti[(resnum, "CB")]]
    og = st["coords"][nti[(resnum, "OG")]]
    p = st["coords"][nti[(resnum, "P")]]
    o1 = st["coords"][nti[(resnum, "O1P")]]
    o2 = st["coords"][nti[(resnum, "O2P")]]
    o3 = st["coords"][nti[(resnum, "O3P")]]
    origin, x, y, z = local_frame(ca, cb, og)
    return {
        "P": to_local(p, origin, x, y, z), "O1P": to_local(o1, origin, x, y, z),
        "O2P": to_local(o2, origin, x, y, z), "O3P": to_local(o3, origin, x, y, z),
    }


def transplant_onto(st, resnum, local_geom):
    nti = st["name_to_idx"]
    ca = st["coords"][nti[(resnum, "CA")]]
    cb = st["coords"][nti[(resnum, "CB")]]
    og = st["coords"][nti[(resnum, "OG")]]
    origin, x, y, z = local_frame(ca, cb, og)
    return {name: to_global(local_geom[name], origin, x, y, z) for name in local_geom}


def clash_report(st, resnum, new_atoms, label):
    """Min distance + contact counts from new_atoms to every OTHER atom in the
    structure (excluding resnum's own atoms AND unresolved/placeholder-coordinate
    atoms -- audit found an unresolved atom can otherwise sit in the comparison set
    undetected), and identifies the single closest offending atom (its chain/residue/
    name) -- reported as a DATA POINT, not as THE mechanistic partner: the audit's
    rotamer sweep showed the specific closest atom changes with oxygen orientation."""
    coords = st["coords"]
    resnum_dump = st["resnum_dump"]
    reschain_dump = st["reschain_dump"]
    resname_dump = st["resname_dump"]
    an_dump = st["an_dump"]
    resolved_dump = st["resolved_dump"]
    other_mask = (resnum_dump != resnum) & resolved_dump
    other_idx = np.where(other_mask)[0]
    other_coords = coords[other_mask]
    best_overall = (1e9, None, None)
    for name, pos in new_atoms.items():
        d = np.linalg.norm(other_coords - pos, axis=1)
        j = int(np.argmin(d))
        orig_i = other_idx[j]
        if d[j] < best_overall[0]:
            best_overall = (d[j], name, orig_i)
    all_dists = np.concatenate([np.linalg.norm(other_coords - pos, axis=1) for pos in new_atoms.values()])
    dmin, atom_name, orig_i = best_overall
    print(f"  [{label}] min dist to rest of structure: {all_dists.min():.3f} A   "
          f"contacts <2.0A: {(all_dists < 2.0).sum()}   <2.5A: {(all_dists < 2.5).sum()}   "
          f"<3.0A: {(all_dists < 3.0).sum()}")
    if orig_i is not None:
        print(f"      closest clash: new atom {atom_name} <-> chain {reschain_dump[orig_i]} "
              f"residue {resnum_dump[orig_i]} ({resname_dump[orig_i]}) atom {an_dump[orig_i]}, "
              f"d={dmin:.3f} A")
    return all_dists.min()


print("Loading true structures...")
cir = load_true("7cir")
dyn = load_true("7dyn")

p4_resnum_cir = cir["pos_to_resnum"][P4_RES]
p6_resnum_cir = cir["pos_to_resnum"][P6_RES]
p4_resnum_dyn = dyn["pos_to_resnum"][P4_RES]
p6_resnum_dyn = dyn["pos_to_resnum"][P6_RES]

print(f"7CIR: residue {p4_resnum_cir}={cir['resname_dump'][cir['name_to_idx'][(p4_resnum_cir,'CA')]]} (pos4), "
      f"residue {p6_resnum_cir}={cir['resname_dump'][cir['name_to_idx'][(p6_resnum_cir,'CA')]]} (pos6)")
print(f"7DYN: residue {p4_resnum_dyn}={dyn['resname_dump'][dyn['name_to_idx'][(p4_resnum_dyn,'CA')]]} (pos4), "
      f"residue {p6_resnum_dyn}={dyn['resname_dump'][dyn['name_to_idx'][(p6_resnum_dyn,'CA')]]} (pos6)")

# --- Sanity check: transplant 7DYN's own P4 geometry onto 7DYN's own residue 6 frame,
# compare to 7DYN's REAL P6 position. Validates the method before trusting it on 7CIR.
print("\n--- Sanity check (transplant method validation on 7DYN itself) ---")
dyn_p4_geom = get_phospho_local_geom(dyn, p4_resnum_dyn)
dyn_hyp_p6 = transplant_onto(dyn, p6_resnum_dyn, dyn_p4_geom)
dyn_real_p6_geom = get_phospho_local_geom(dyn, p6_resnum_dyn)  # real local coords (unused directly)
nti = dyn["name_to_idx"]
coords = dyn["coords"]
for name in ("P", "O1P", "O2P", "O3P"):
    real_pos = coords[nti[(p6_resnum_dyn, name)]]
    hyp_pos = dyn_hyp_p6[name]
    print(f"  {name}: hypothetical-vs-real distance = {np.linalg.norm(real_pos - hyp_pos):.3f} A")

# --- The actual test: transplant 7CIR's own P4 geometry onto 7CIR's real,
# UNMOVED residue-6 frame (hypothetical "P6 phosphorylated but backbone didn't move").
print("\n--- Main test: hypothetical SEP6 grafted onto 7CIR's real (unmoved) backbone ---")
cir_p4_geom = get_phospho_local_geom(cir, p4_resnum_cir)
cir_hyp_p6 = transplant_onto(cir, p6_resnum_cir, cir_p4_geom)
clash_report(cir, p6_resnum_cir, cir_hyp_p6, "7CIR hypothetical SEP6 (backbone NOT moved)")

print("\n--- Control: 7DYN's REAL P6 phosphate (backbone DID move, real experimental structure) ---")
dyn_real_p6 = {name: coords[nti[(p6_resnum_dyn, name)]] for name in ("P", "O1P", "O2P", "O3P")}
clash_report(dyn, p6_resnum_dyn, dyn_real_p6, "7DYN real SEP6 (backbone moved)")

print("\n--- Control: 7CIR's REAL Ser6 OG (unmodified, no phosphate, as-is) ---")
# just report min distance of the OG atom itself to rest of structure, as a baseline
# for how tight/loose that pocket is even without the phosphate's bulk
cir_og = {"OG": cir["coords"][cir["name_to_idx"][(p6_resnum_cir, "OG")]]}
clash_report(cir, p6_resnum_cir, cir_og, "7CIR real Ser6 OG only (no phosphate)")

print(f"\n--- Extra control: 7CIQ (fully unmodified, no P4 or P6 phospho) Ser6 OG, "
      f"from arm {ARM_7CIQ!r} (no 7ciq dump in {ARM!r}) ---")
ciq = load_true("7ciq", arm=ARM_7CIQ)
p6_resnum_ciq = ciq["pos_to_resnum"][P6_RES]
print(f"7CIQ: residue {p6_resnum_ciq}="
      f"{ciq['resname_dump'][ciq['name_to_idx'][(p6_resnum_ciq,'CA')]]} (pos6)")
ciq_og = {"OG": ciq["coords"][ciq["name_to_idx"][(p6_resnum_ciq, "OG")]]}
clash_report(ciq, p6_resnum_ciq, ciq_og, "7CIQ real Ser6 OG only (fully unmodified)")

# same hypothetical-SEP6 graft test on 7CIQ's backbone, using 7CIR's P4 donor geometry
# (7CIQ has no phosphate of its own to borrow from)
ciq_hyp_p6 = transplant_onto(ciq, p6_resnum_ciq, cir_p4_geom)
clash_report(ciq, p6_resnum_ciq, ciq_hyp_p6, "7CIQ hypothetical SEP6 (fully unmodified backbone)")
