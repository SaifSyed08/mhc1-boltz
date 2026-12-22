#!/usr/bin/env python3
"""Test the audit-confirmed clash mechanism as an oracle-free selection signal.

7DYN's own 50 predicted samples each carry a REAL predicted SEP6 (no transplant needed --
Boltz predicts this residue as phosphorylated because the input says so). For each sample,
measure the "groove clearance" of the predicted P6 phosphate: min distance from its heavy
atoms to the rest of that SAME sample's predicted structure (excluding residue 6, excluding
unresolved atoms). If the mechanism is real, samples where Boltz correctly moved P6 away
from the groove floor (high clearance, like the true 5.3 A) should also be closer to the
true pep_rmsd than samples where it didn't (low clearance, clash-like, closer to the 7CIR/
7CIQ unmoved-backbone numbers of ~1.7-2.5 A).
"""
import json
import sys

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402
from mechanism_clash_test import P6_RES  # noqa: E402

ARM = "runs/eval_val99/conf_real_20261216"
PID = "7dyn"


def load_pred_meta(pid):
    ra = SP.Rec(pid, ARM)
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
            resolved_dump[dump_i] = ra.resolved[src_i]
            an_dump[dump_i] = ra.an[src_i]

    chain_resnums = {}
    for i in range(n):
        chain_resnums.setdefault(int(reschain_dump[i]), set()).add(int(resnum_dump[i]))
    pep_chain = None
    for c, rs in chain_resnums.items():
        if 8 <= len(rs) <= 12:
            pep_chain = c
            break
    pep_resnums_sorted = sorted(chain_resnums[pep_chain])
    pos_to_resnum = {pos + 1: rnum for pos, rnum in enumerate(pep_resnums_sorted)}
    name_to_idx = {}
    for i in range(n):
        name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i
    return ra, {
        "resname_dump": resname_dump, "reschain_dump": reschain_dump,
        "resnum_dump": resnum_dump, "an_dump": an_dump, "resolved_dump": resolved_dump,
        "name_to_idx": name_to_idx, "pos_to_resnum": pos_to_resnum, "n": n,
    }


ra, meta = load_pred_meta(PID)
p6_resnum = meta["pos_to_resnum"][P6_RES]
nti = meta["name_to_idx"]
resnum_dump = meta["resnum_dump"]
resolved_dump = meta["resolved_dump"]
other_mask = (resnum_dump != p6_resnum) & resolved_dump
other_idx_fixed = np.where(other_mask)[0]

sep6_atoms = ["P", "O1P", "O2P", "O3P"]
p6_atom_idx = [nti[(p6_resnum, a)] for a in sep6_atoms]

n_samples = ra.pred.shape[0]
clearance = np.zeros(n_samples)
for k in range(n_samples):
    sample_coords = ra.pred[k]  # (n, 3)
    other_coords = sample_coords[other_idx_fixed]
    dmins = []
    for ai in p6_atom_idx:
        pos = sample_coords[ai]
        d = np.linalg.norm(other_coords - pos, axis=1)
        dmins.append(d.min())
    clearance[k] = min(dmins)

print(f"{PID}: groove clearance per sample (min dist, predicted P6 phosphate to rest of "
      f"that sample's own structure), n={n_samples}")
print(f"  range: {clearance.min():.3f} - {clearance.max():.3f} A, median {np.median(clearance):.3f} A")

# pull pep_rmsd from the jsonl (already have local copies from earlier in the session)
BASE = "runs/eval_val99/conf_real_20261216"
rmsd = None
for rank in (0, 1, 2):
    with open(f"{BASE}/val_peptide_rank{rank}.jsonl") as f:
        for line in f:
            rec = json.loads(line)
            if rec["record_id"] == PID:
                rmsd = np.array(rec["pep_rmsd"])
                break
    if rmsd is not None:
        break

rho, p = spearmanr(clearance, rmsd)
print(f"Spearman(groove_clearance, pep_rmsd): rho={rho:.4f} p={p:.4g}")

best_i = np.argmax(clearance)
oracle_i = np.argmin(rmsd)
rank_of_best = int(np.sum(rmsd < rmsd[best_i])) + 1
print(f"Top-1 pick by max clearance: sample #{best_i}, clearance={clearance[best_i]:.3f} A, "
      f"pep_rmsd={rmsd[best_i]:.3f} A (rank {rank_of_best}/{n_samples})")
print(f"Oracle-best: sample #{oracle_i}, pep_rmsd={rmsd[oracle_i]:.3f} A, "
      f"clearance={clearance[oracle_i]:.3f} A")

# also: what does Boltz's own top-1 (by confidence_score) look like on this axis?
# (for context only -- not re-deriving confidence_score here, just report clearance distribution)
low_clash = (clearance < 3.0).sum()
print(f"Samples with clash-range clearance (<3.0 A, like the unmoved-backbone hypothetical): "
      f"{low_clash}/{n_samples}")
