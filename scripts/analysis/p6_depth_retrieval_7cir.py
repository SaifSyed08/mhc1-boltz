#!/usr/bin/env python3
"""Does P6 DEPTH (not SASA burial) retrieve well on 7CIR, the way burial already does?
aaa327c found depth beats burial in raw correlation (rho=0.95 vs 0.75) on this exact pool,
but RESULT_p6_burial_basin200.md's retrieval table (+1.287/+0.840/+0.764 A gain, top-1/5/10,
4/4 folds) was only ever computed with SASA burial. Redo it with depth, same pool, same
blocks, direct comparison.
"""
import sys, json
import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402

ROOT = "runs/eval_val99"
BLOCKS = ["20261216", "20261217", "20261218", "20261219"]
PID = "7cir"

arm0 = f"{ROOT}/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{BLOCKS[0]}"
ra0 = SP.Rec("7cir", arm0)
ga0 = ra0.groove_map()
sg = sorted(ga0.keys())
GA = np.array([ga0[k] for k in sg])
ref = ra0.true[GA]
centroid = ref.mean(axis=0)
_, _, Vt = np.linalg.svd(ref - centroid)
normal = Vt[-1]

rb0 = SP.Rec(PID, arm0)
try:
    pa0 = rb0.peptide_map()
except AttributeError:
    import score_state_contrast as S
    pa0 = S.peptide_map(rb0)
sp_ = sorted(pa0.keys())
assert sp_ == list(range(10))
xa0 = ra0.true[np.array([pa0[k] for k in sp_])]
d_true_p6_sign = float((xa0[5] - centroid) @ normal)  # P6 = index 5
if d_true_p6_sign < 0:
    normal = -normal

all_depth_p6 = []
all_rmsd = []
block_ids = []

for b in BLOCKS:
    arm = f"{ROOT}/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{b}"
    ra = SP.Rec("7cir", arm)
    rb = SP.Rec(PID, arm)
    ga = ra.groove_map()
    sgb = sorted(ga.keys())
    assert sgb == sg
    GAb = np.array([ga[k] for k in sgb])
    try:
        pa = rb.peptide_map()
    except AttributeError:
        import score_state_contrast as S
        pa = S.peptide_map(rb)
    spb = sorted(pa.keys())
    assert spb == list(range(10))
    PA = np.array([pa[k] for k in spb])

    n = len(rb.pred)
    kab = [SP.kabsch(rb.pred[k][GAb], ref) for k in range(n)]
    Pa = np.stack([kab[k](rb.pred[k][PA]) for k in range(n)])
    depth_p6 = (Pa[:, 5] - centroid) @ normal  # P6 only
    all_depth_p6.append(depth_p6)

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
    block_ids.append(b)
    print(f"block {b}: n={n}, P6 depth median {np.median(depth_p6):.3f}, "
          f"rmsd median {np.median(rmsd_block):.3f}")

depth_p6 = np.concatenate(all_depth_p6)
rmsd = np.concatenate(all_rmsd)
N = len(rmsd)
print(f"\nTotal n={N}")

from scipy.stats import spearmanr
rho, p = spearmanr(depth_p6, rmsd)
print(f"Spearman(P6 depth, rmsd): rho={rho:.4f} p={p:.4g}  (expect negative: higher depth -> lower rmsd, matching aaa327c's sign convention on Delta)")

print("\n--- Retrieval table: rank by HIGH P6 depth (same convention as burial, which also ranked by closeness-to-7CIR) ---")
order = np.argsort(-depth_p6)  # descending depth = top pick first
rng = np.random.default_rng(0)
for k in (1, 5, 10):
    topk_best = rmsd[order[:k]].min()
    draws = rng.choice(N, size=(1000, k), replace=True)
    random_best = np.array([rmsd[d].min() for d in draws]).mean()
    print(f"top-{k}: best rmsd {topk_best:.3f}  random best-of-{k} (1000 draws) {random_best:.3f}  gain {random_best-topk_best:+.3f}")

print("\nPer-block: own-block top-1 by depth vs own-block mean (random baseline)")
offsets = np.cumsum([0] + [len(x) for x in all_depth_p6])
wins = 0
for i, b in enumerate(block_ids):
    sl = slice(offsets[i], offsets[i+1])
    d_blk = depth_p6[sl]
    r_blk = rmsd[sl]
    top1 = r_blk[np.argmax(d_blk)]
    rand_mean = r_blk.mean()
    beat = top1 < rand_mean
    wins += beat
    print(f"  {b}: top1-by-depth={top1:.3f}  block-mean={rand_mean:.3f}  {'beats' if beat else 'LOSES TO'} random")
print(f"{wins}/4 folds beat random")

oracle_i = np.argmin(rmsd)
print(f"\nOracle best overall: rmsd={rmsd[oracle_i]:.3f}, its P6 depth rank = {int((-depth_p6 < -depth_p6[oracle_i]).sum())+1}/{N}")
