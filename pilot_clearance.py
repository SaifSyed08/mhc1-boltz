#!/usr/bin/env python3
"""True (hard-min) clash clearance per sample, for every arm of the clash-guidance
pilot, reusing the exact pattern already used in cluster_clash_generalized.py this
session (score_phosbench.Rec + openmm_minimize.build_metadata)."""
import sys
import numpy as np

sys.path.insert(0, "scripts/analysis")
sys.path.insert(0, "scripts")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402

PID = "7dyn"
PEP_POS_BY_SITE = {"p6": 5, "p4": 3}  # 0-indexed peptide position (P6=6th residue 1-indexed, P4=4th)


def peptide_map(rb):
    try:
        return rb.peptide_map()
    except AttributeError:
        import score_state_contrast as S
        return S.peptide_map(rb)


def load_pred_meta(pid, ra):
    n = ra.n_kept
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(pid)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    resolved_dump = np.zeros(n, dtype=bool)
    an_dump = [None] * n
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            resnum_dump[dump_i] = atom_res[src_i]
            resolved_dump[dump_i] = ra.resolved[dump_i]
            an_dump[dump_i] = ra.an[src_i]
    name_to_idx = {}
    for i in range(n):
        name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i
    return resnum_dump, resolved_dump, name_to_idx


def clearance_for_arm(arm_dir, site):
    rb = SP.Rec(PID, arm_dir)
    pa = peptide_map(rb)
    sp_ = sorted(pa.keys())
    assert sp_ == list(range(len(sp_))), sp_
    pep_ca_idx = [pa[k] for k in sp_]
    resnum_dump, resolved_dump, name_to_idx = load_pred_meta(PID, rb)
    p_resnum = int(resnum_dump[pep_ca_idx[PEP_POS_BY_SITE[site]]])
    sep_atoms = ["P", "O1P", "O2P", "O3P"]
    p_atom_idx = [name_to_idx[(p_resnum, a)] for a in sep_atoms]
    other_mask = (resnum_dump != p_resnum) & resolved_dump
    other_idx = np.where(other_mask)[0]
    n = len(rb.pred)
    clearance = np.zeros(n)
    for k in range(n):
        coords = rb.pred[k]
        other_coords = coords[other_idx]
        dmins = [np.linalg.norm(other_coords - coords[ai], axis=1).min() for ai in p_atom_idx]
        clearance[k] = min(dmins)
    return clearance


if __name__ == "__main__":
    arms = ["w0_p6", "w0.1_p6", "w0.3_p6", "w1.0_p6", "w0_p4", "w0.1_p4", "w0.3_p4", "w1.0_p4"]
    for arm in arms:
        site = "p6" if arm.endswith("_p6") else "p4"
        d = f"runs/clashguid_pilot_{arm}"
        try:
            c = clearance_for_arm(d, site)
        except Exception as e:
            print(f"{arm:<10} FAILED: {type(e).__name__}: {e}")
            continue
        print(f"{arm:<10} n={len(c):<3} mean_clearance={c.mean():.3f} median={np.median(c):.3f} "
              f"min={c.min():.3f} max={c.max():.3f}")
