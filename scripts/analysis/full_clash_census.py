#!/usr/bin/env python3
"""Broader atomic-clash census: does the P6-phosphate-only clash check miss diagnostic
clash cases at OTHER peptide positions, or in OTHER atoms of P6 itself (not just the
phosphate oxygens)?

Extends groove_clearance_selection.py / combined_cluster_clash.py's P6-phosphate-only
clearance (RESULT_p6_clash_mechanism.md) to ALL 10 peptide positions, using ALL of each
residue's resolved heavy atoms (not just the phosphate terminal atoms), same self-clash
definition (own residue's atoms vs rest of the same sample's own predicted structure).

Pool: 7dyn-conditioned, 4 basin blocks (20261216-20261219), n=200 -- same pool as
RESULT_oracle_free_cluster_plus_clash.md, so results are directly comparable to the
P6-only number already reported there.

Oracle-free at computation time (uses only each sample's own coordinates); rmsd used
only for the correlation check after, same convention as every prior selector report.
Pre-registering before computing: testing 10 positions x {clearance, total-clash-count}
= 20 correlations, Bonferroni-ish threshold 0.05/20 = 0.0025, matching the multiple-
testing discipline RESULT_the_selector_fails_and_why.md established.
"""
import sys
import json
import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402

ROOT = "runs/eval_val99"
BLOCKS = ["20261216", "20261217", "20261218", "20261219"]
PID = "7dyn"
CLASH_CUTOFF = 2.5  # A, matches check_backbone_geometry.py's general clash flag


def load_pred_meta(pid, ra):
    n = ra.n_kept
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(pid)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    resolved_dump = np.zeros(n, dtype=bool)
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            resnum_dump[dump_i] = atom_res[src_i]
            resolved_dump[dump_i] = ra.resolved[src_i]
    return resnum_dump, resolved_dump


all_clearance = []   # (N, 10): per-position min clearance
all_nclash = []      # (N, 10): per-position count of own-atoms-within-cutoff
all_rmsd = []

for b in BLOCKS:
    arm = f"{ROOT}/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{b}"
    rb = SP.Rec(PID, arm)
    try:
        pa = rb.peptide_map()
    except AttributeError:
        import score_state_contrast as S
        pa = S.peptide_map(rb)
    sp_ = sorted(pa.keys())
    assert sp_ == list(range(10)), sp_
    PA = np.array([pa[k] for k in sp_])

    n = len(rb.pred)
    resnum_dump, resolved_dump = load_pred_meta(PID, rb)

    # which residue number does each of the 10 CA-indexed positions correspond to
    pos_resnum = [int(resnum_dump[PA[k]]) for k in range(10)]

    clearance_block = np.zeros((n, 10))
    nclash_block = np.zeros((n, 10))
    for k in range(n):
        coords = rb.pred[k]
        for pos in range(10):
            rnum = pos_resnum[pos]
            self_mask = (resnum_dump == rnum) & resolved_dump
            other_mask = (resnum_dump != rnum) & resolved_dump
            self_idx = np.where(self_mask)[0]
            other_idx = np.where(other_mask)[0]
            if len(self_idx) == 0 or len(other_idx) == 0:
                clearance_block[k, pos] = np.nan
                nclash_block[k, pos] = np.nan
                continue
            other_coords = coords[other_idx]
            dmins = np.array([np.linalg.norm(other_coords - coords[ai], axis=1).min()
                               for ai in self_idx])
            clearance_block[k, pos] = dmins.min()
            nclash_block[k, pos] = int((dmins < CLASH_CUTOFF).sum())

    all_clearance.append(clearance_block)
    all_nclash.append(nclash_block)

    rmsd_block = None
    for rank in (0, 1, 2):
        with open(f"{arm}/val_peptide_rank{rank}.jsonl") as f:
            for line in f:
                jr = json.loads(line)
                if jr["record_id"] == PID:
                    rmsd_block = np.array(jr["pep_rmsd"])
                    break
        if rmsd_block is not None:
            break
    assert rmsd_block is not None and len(rmsd_block) == n
    all_rmsd.append(rmsd_block)
    print(f"block {b}: n={n} done")

clearance = np.concatenate(all_clearance, axis=0)  # (200,10)
nclash = np.concatenate(all_nclash, axis=0)
rmsd = np.concatenate(all_rmsd)
N = len(rmsd)
print(f"\nTotal n={N}\n")

print("Per-position correlation with pep_rmsd (Spearman), positions 0-9 (P6 is index 5):")
print(f"{'pos':>4}{'clearance_rho':>16}{'clearance_p':>14}{'nclash_rho':>14}{'nclash_p':>13}")
n_tests = 0
hits = []
for pos in range(10):
    c = clearance[:, pos]
    x = nclash[:, pos]
    ok = ~np.isnan(c)
    if ok.sum() < 10:
        print(f"{pos:>4}  (too few resolved)")
        continue
    rho_c, p_c = spearmanr(c[ok], rmsd[ok])
    rho_x, p_x = spearmanr(x[ok], rmsd[ok])
    n_tests += 2
    flag_c = "  **" if p_c < 0.0025 else ""
    flag_x = "  **" if p_x < 0.0025 else ""
    print(f"{pos:>4}{rho_c:>16.3f}{p_c:>14.4g}{flag_c}{rho_x:>14.3f}{p_x:>13.4g}{flag_x}")
    if p_c < 0.0025:
        hits.append((pos, "clearance", rho_c, p_c))
    if p_x < 0.0025:
        hits.append((pos, "nclash", rho_x, p_x))

print(f"\n{n_tests} tests run, Bonferroni threshold 0.05/{n_tests}={0.05/n_tests:.5f}")
print(f"Significant (**) at that threshold: {hits}")

print("\n--- aggregate: total clash count across ALL 10 positions per sample ---")
total_nclash = np.nansum(nclash, axis=1)
rho_tot, p_tot = spearmanr(total_nclash, rmsd)
print(f"total_nclash vs rmsd: rho={rho_tot:.3f} p={p_tot:.4g}")

print("\n--- aggregate: min clearance across ALL 10 positions (worst clash anywhere) ---")
min_clear_any = np.nanmin(clearance, axis=1)
rho_min, p_min = spearmanr(min_clear_any, rmsd)
print(f"min_clearance_any_position vs rmsd: rho={rho_min:.3f} p={p_min:.4g}")

np.savez("/tmp/full_clash_census_7dyn.npz", clearance=clearance, nclash=nclash, rmsd=rmsd)
