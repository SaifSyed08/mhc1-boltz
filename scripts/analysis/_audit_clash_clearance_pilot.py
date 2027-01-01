import sys, json
import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402
from score_state_contrast import peptide_map  # noqa: E402

PID = "7dyn"
# 0-indexed peptide position guided in each arm
SITE_POS = {"p6": 5, "p4": 3}

def load_pred_meta(pid, rb):
    n = rb.n_kept
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(pid)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    resolved_dump = np.zeros(n, dtype=bool)
    an_dump = [None] * n
    for src_i, dump_i in enumerate(rb.remap):
        if dump_i >= 0:
            resnum_dump[dump_i] = atom_res[src_i]
            resolved_dump[dump_i] = rb.resolved[dump_i]
            an_dump[dump_i] = rb.an[src_i]
    name_to_idx = {}
    for i in range(n):
        name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i
    return resnum_dump, resolved_dump, name_to_idx

def clearance_for_arm(arm_dir, phospho_pos):
    rb = SP.Rec(PID, arm_dir)
    pa = peptide_map(rb)
    spb = sorted(pa.keys())
    assert spb == list(range(len(spb))), (arm_dir, spb)
    PA = np.array([pa[k] for k in spb])

    n = len(rb.pred)
    resnum_dump, resolved_dump, name_to_idx = load_pred_meta(PID, rb)
    p_ca_dumpidx = PA[phospho_pos]
    p_resnum_actual = int(resnum_dump[p_ca_dumpidx])
    sep_atoms = ["P", "O1P", "O2P", "O3P"]
    p_atom_idx = [name_to_idx[(p_resnum_actual, a)] for a in sep_atoms]
    other_mask = (resnum_dump != p_resnum_actual) & resolved_dump
    other_idx = np.where(other_mask)[0]

    clearance = np.zeros(n)
    for k in range(n):
        coords = rb.pred[k]
        other_coords = coords[other_idx]
        dmins = [np.linalg.norm(other_coords - coords[ai], axis=1).min() for ai in p_atom_idx]
        clearance[k] = min(dmins)
    return clearance

ws = ["0", "0.1", "0.3", "1.0"]
for site in ("p6", "p4"):
    print(f"=== site {site} (guided residue pos 0-idx {SITE_POS[site]}) ===")
    means = []
    for w in ws:
        arm_dir = f"runs/clashguid_pilot_w{w}_{site}"
        clearance = clearance_for_arm(arm_dir, SITE_POS[site])
        means.append(clearance.mean())
        print(f"  w={w}: n={len(clearance)} mean_clearance={clearance.mean():.4f}  min={clearance.min():.3f} max={clearance.max():.3f}")
    print(f"  means across w: {[round(m,4) for m in means]}")
