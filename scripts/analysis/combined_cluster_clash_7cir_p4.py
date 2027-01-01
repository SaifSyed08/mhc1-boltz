#!/usr/bin/env python3
"""Same method as combined_cluster_clash.py (9d633ef), adapted for 7CIR, whose real
phosphosite is P4 (SEP), not P6 (plain SER there) -- so the clash-labeling signal uses
P4's phosphate atoms instead of P6's. Per RESULT_mechanism_generalization_p4_vs_p6.md,
P4's real structure keeps a much tighter residual contact (2.536 A) than P6's full
relief (5.294 A) -- "the room problem generalizes; the clean-relief mechanism does not."
So this is a genuine test of whether the combined approach still works when the
underlying clash-clearance contrast is weaker, not an assumed replay of the 7DYN result.

Pool: SAME 4 basin blocks used for 7DYN (20261216-20261219) -- confirmed each block's
structures/ dir holds both 7cir and 7dyn dumps, scored under each record's own correct
conditioning (7cir: P4-only phospho, matching its crystal).
"""
import sys
import json
import numpy as np
from scipy.stats import mannwhitneyu

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402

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
assert sp_ == list(range(10)), sp_

xa0 = ra0.true[np.array([pa0[k] for k in sp_])]
d_true_p4_sign = float((xa0[3] - centroid) @ normal)  # P4 = index 3
if d_true_p4_sign < 0:
    normal = -normal


def load_pred_meta(pid, ra):
    n = ra.n_kept
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(pid)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    resolved_dump = np.zeros(n, dtype=bool)
    an_dump = [None] * n
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            resnum_dump[dump_i] = atom_res[src_i]
            resolved_dump[dump_i] = ra.resolved[src_i]
            an_dump[dump_i] = ra.an[src_i]
    name_to_idx = {}
    for i in range(n):
        name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i
    return resnum_dump, resolved_dump, name_to_idx


all_depth = []
all_clearance = []
all_rmsd = []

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
    depth_all = (Pa - centroid) @ normal
    all_depth.append(depth_all[:, [3, 4, 5, 6]])  # P4..P7

    resnum_dump, resolved_dump, name_to_idx = load_pred_meta(PID, rb)
    p4_ca_dumpidx = PA[3]
    p4_resnum_actual = int(resnum_dump[p4_ca_dumpidx])
    sep4_atoms = ["P", "O1P", "O2P", "O3P"]
    try:
        p4_atom_idx = [name_to_idx[(p4_resnum_actual, a)] for a in sep4_atoms]
    except KeyError as e:
        print(f"  !! block {b}: missing phosphate atom {e} at P4 resnum {p4_resnum_actual} "
              f"-- this sample's P4 is not SEP in the dump topology, aborting block")
        raise
    other_mask = (resnum_dump != p4_resnum_actual) & resolved_dump
    other_idx = np.where(other_mask)[0]

    clearance = np.zeros(n)
    for k in range(n):
        coords = rb.pred[k]
        other_coords = coords[other_idx]
        dmins = [np.linalg.norm(other_coords - coords[ai], axis=1).min() for ai in p4_atom_idx]
        clearance[k] = min(dmins)
    all_clearance.append(clearance)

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

    print(f"block {b}: n={n}, P4 clearance median {np.median(clearance):.3f}, "
          f"rmsd median {np.median(rmsd_block):.3f}")

depth = np.concatenate(all_depth, axis=0)
clearance = np.concatenate(all_clearance)
rmsd = np.concatenate(all_rmsd)
N = depth.shape[0]
print(f"\nTotal n={N}")

z = (depth - depth.mean(axis=0)) / depth.std(axis=0)


def kmeans2(X, n_restarts=20, seed=0):
    rng = np.random.default_rng(seed)
    best_inertia = np.inf
    best_labels = None
    for r in range(n_restarts):
        idx = rng.choice(len(X), size=2, replace=False)
        centers = X[idx].copy()
        for _ in range(100):
            d0 = np.linalg.norm(X - centers[0], axis=1)
            d1 = np.linalg.norm(X - centers[1], axis=1)
            labels = (d1 < d0).astype(int)
            new_centers = np.stack([X[labels == c].mean(axis=0) if (labels == c).any() else centers[c] for c in (0, 1)])
            if np.allclose(new_centers, centers):
                break
            centers = new_centers
        inertia = sum(np.linalg.norm(X[labels == c] - centers[c], axis=1).sum() for c in (0, 1))
        if inertia < best_inertia:
            best_inertia, best_labels = inertia, labels
    return best_labels


labels = kmeans2(z)
n0, n1 = (labels == 0).sum(), (labels == 1).sum()
print(f"Cluster sizes: {n0} / {n1}")

mean_clear_0 = clearance[labels == 0].mean()
mean_clear_1 = clearance[labels == 1].mean()
print(f"Mean P4 clearance: cluster0={mean_clear_0:.3f} A, cluster1={mean_clear_1:.3f} A")

chosen = 0 if mean_clear_0 > mean_clear_1 else 1
rejected = 1 - chosen
print(f"Oracle-free pick (higher mean clearance = less clash): cluster {chosen}")

rmsd_full = rmsd.mean()
rmsd_chosen = rmsd[labels == chosen].mean()
rmsd_rejected = rmsd[labels == rejected].mean()
print(f"\nFull pool (n={N}): mean rmsd {rmsd_full:.3f}, median {np.median(rmsd):.3f}")
print(f"Chosen cluster (n={(labels==chosen).sum()}): mean rmsd {rmsd_chosen:.3f}, "
      f"median {np.median(rmsd[labels==chosen]):.3f}")
print(f"Rejected cluster (n={(labels==rejected).sum()}): mean rmsd {rmsd_rejected:.3f}, "
      f"median {np.median(rmsd[labels==rejected]):.3f}")

u, p = mannwhitneyu(rmsd[labels == chosen], rmsd[labels == rejected], alternative="two-sided")
print(f"Mann-Whitney chosen vs rejected rmsd: U={u:.1f} p={p:.4g}")

print("\nPer-block breakdown:")
offsets = np.cumsum([0] + [len(x) for x in all_clearance])
for i, b in enumerate(BLOCKS):
    sl = slice(offsets[i], offsets[i+1])
    lb = labels[sl]
    rb_ = rmsd[sl]
    if (lb == chosen).any() and (lb == rejected).any():
        print(f"  {b}: kept mean {rb_[lb==chosen].mean():.3f}  discarded mean {rb_[lb==rejected].mean():.3f}")
    else:
        print(f"  {b}: one cluster absent in this block (chosen={  (lb==chosen).sum()}, rejected={(lb==rejected).sum()})")

best_i = np.argmax(clearance)
oracle_i = np.argmin(rmsd)
print(f"\nTop-1 by max P4 clearance: rmsd={rmsd[best_i]:.3f} (rank {int((rmsd<rmsd[best_i]).sum())+1}/{N})")
print(f"Oracle best overall: rmsd={rmsd[oracle_i]:.3f}, clearance={clearance[oracle_i]:.3f}")
