#!/usr/bin/env python3
"""SASA-burial variant of the P4-P7 clustering, same 7DYN 200-sample basin pool.
Run with .venv-sasa's python (has freesasa)."""
import sys
import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402
from pred_sasa import sasa, RADII  # noqa: E402

ROOT = "runs/eval_val99"
BLOCKS = ["20261216", "20261217", "20261218", "20261219"]
PID = "7dyn"
PROBE = 1.4

d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(PID)


def load_meta(ra):
    n = ra.n_kept
    resnum_dump = np.full(n, -1, dtype=np.int64)
    chain_dump = np.full(n, -1, dtype=np.int64)
    elem_dump = np.zeros(n, dtype=np.int64)
    an_dump = [None] * n
    resolved_dump = np.zeros(n, dtype=bool)
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            resnum_dump[dump_i] = atom_res[src_i]
            chain_dump[dump_i] = atom_chain[src_i]
            elem_dump[dump_i] = int(elem_src[src_i])
            an_dump[dump_i] = ra.an[src_i]
            resolved_dump[dump_i] = ra.resolved[src_i]
    return resnum_dump, chain_dump, elem_dump, an_dump, resolved_dump


def burial(xyz, elem, tgt, pep_other, env):
    n = len(tgt)
    idx_alone = list(tgt) + list(pep_other)
    alone = sasa(xyz[idx_alone], elem[idx_alone], PROBE)[:n]
    idx_whole = list(tgt) + list(pep_other) + list(env)
    whole = sasa(xyz[idx_whole], elem[idx_whole], PROBE)[:n]
    a, c = sum(alone), sum(whole)
    if a <= 0:
        return 0.0
    return 1.0 - c / a


all_burial = []  # (N,4)
all_rmsd = []

for b in BLOCKS:
    arm = f"{ROOT}/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{b}"
    rb = SP.Rec(PID, arm)
    resnum_dump, chain_dump, elem_dump, an_dump, resolved_dump = load_meta(rb)

    try:
        pa = rb.peptide_map()
    except AttributeError:
        import score_state_contrast as S
        pa = S.peptide_map(rb)
    pep_resnums = sorted(set(resnum_dump[pa[k]] for k in pa))
    pos_to_resnum = {pos: rn_ for pos, rn_ in enumerate(pep_resnums)}  # 0-idx pos -> resnum

    pep_mask = np.isin(resnum_dump, pep_resnums) & resolved_dump
    pep_idx_all = np.where(pep_mask)[0]
    env_idx_all = np.where(resolved_dump & ~pep_mask)[0]

    n = len(rb.pred)
    burial_block = np.zeros((n, 4))
    for si in range(n):
        xyz = rb.pred[si]
        for col, pos in enumerate([3, 4, 5, 6]):  # P4,P5,P6,P7 (0-idx positions 3-6)
            resnum = pos_to_resnum[pos]
            tgt = np.where((resnum_dump == resnum) & resolved_dump)[0]
            pep_other = np.array([i for i in pep_idx_all if i not in set(tgt)])
            burial_block[si, col] = burial(xyz, elem_dump, tgt, pep_other, env_idx_all)
    all_burial.append(burial_block)

    with open(f"{arm}/val_peptide_rank1.jsonl") as f:
        import json as _json
        rec = _json.loads(f.readline())
    assert rec["record_id"] == PID
    all_rmsd.append(np.array(rec["pep_rmsd"]))
    print(f"block {b}: done, burial medians {np.median(burial_block, axis=0)}")

burial_all = np.concatenate(all_burial, axis=0)
rmsd = np.concatenate(all_rmsd)
np.savez("/tmp/sasa_burial_7dyn.npz", burial=burial_all, rmsd=rmsd)
print("saved /tmp/sasa_burial_7dyn.npz")
print("burial P4-P7 ranges:", burial_all.min(axis=0), burial_all.max(axis=0))
