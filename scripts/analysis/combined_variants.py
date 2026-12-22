#!/usr/bin/env python3
"""Combine the P4-P7 unsupervised burial-shape clustering (RESULT_burial_shape_fingerprint.md,
Design 2, true oracle-free) with the audit-confirmed P6 clash mechanism
(RESULT_p6_clash_mechanism.md / groove_clearance_selection.py) as the cluster-LABELING signal,
instead of a crystal reference. Fully oracle-free end to end: no crystal truth is used to form
the clusters OR to pick which one to trust -- only the sample's own predicted coordinates.

Pool: 7dyn-conditioned, 4 basin blocks (20261216-20261219), same pool used in
RESULT_burial_shape_fingerprint.md and p6_depth_proxy.py. n=200 (4x50).
"""
import sys
import numpy as np
from scipy.stats import mannwhitneyu

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402
from mechanism_clash_test import P6_RES  # noqa: E402

ROOT = "runs/eval_val99"
BLOCKS = ["20261216", "20261217", "20261218", "20261219"]
PID = "7dyn"

# ---- groove frame, fixed from block 0 (same construction as p6_depth_proxy.py) ----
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
pa0 = rb0.peptide_map() if hasattr(rb0, "peptide_map") else None
if pa0 is None:
    import score_state_contrast as S
    pa0 = S.peptide_map(rb0)
sp_ = sorted(pa0.keys())
assert sp_ == list(range(10)), sp_
d_true_p6 = float((ra0.true[ga0[next(k for k in sg if True)]] - centroid) @ normal)  # placeholder unused

# fix sign using 7CIR's own crystal P6 (consistent w/ p6_depth_proxy.py convention)
xa0 = ra0.true[np.array([pa0[k] for k in sp_])]
d_true_p6_sign = float((xa0[5] - centroid) @ normal)
if d_true_p6_sign < 0:
    normal = -normal

# ---- metadata for atom-level clash computation (record-level, block-invariant) ----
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

all_depth = []  # (N,4): P4,P5,P6,P7
all_depth10 = []  # (N,10): all positions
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
    depth_all = (Pa - centroid) @ normal  # (n,10)
    all_depth.append(depth_all[:, [3, 4, 5, 6]])  # P4..P7 (0-idx cols 3-6)
    all_depth10.append(depth_all)  # all 10 positions, for the variant comparison

    resnum_dump, resolved_dump, name_to_idx = load_pred_meta(PID, rb)
    p6_resnum = pa[5]  # not used directly; need actual residue number not CA index
    # recover p6 residue number from metadata via atom_res at rb's own remap -- use resnum_dump
    # find p6 resnum: it's whichever resnum's CA maps to PA[5]
    p6_ca_dumpidx = PA[5]
    p6_resnum_actual = int(resnum_dump[p6_ca_dumpidx])
    sep6_atoms = ["P", "O1P", "O2P", "O3P"]
    p6_atom_idx = [name_to_idx[(p6_resnum_actual, a)] for a in sep6_atoms]
    other_mask = (resnum_dump != p6_resnum_actual) & resolved_dump
    other_idx = np.where(other_mask)[0]

    clearance = np.zeros(n)
    for k in range(n):
        coords = rb.pred[k]
        other_coords = coords[other_idx]
        dmins = [np.linalg.norm(other_coords - coords[ai], axis=1).min() for ai in p6_atom_idx]
        clearance[k] = min(dmins)
    all_clearance.append(clearance)

    # rmsd: read the precomputed pep_rmsd straight from this block's own jsonl
    # (rank is whichever of 0/1/2 carries this record_id -- avoids re-deriving frames)
    import json as _json
    rmsd_block = None
    for rank in (0, 1, 2):
        with open(f"{arm}/val_peptide_rank{rank}.jsonl") as f:
            for line in f:
                jr = _json.loads(line)
                if jr["record_id"] == PID:
                    rmsd_block = np.array(jr["pep_rmsd"])
                    break
        if rmsd_block is not None:
            break
    assert rmsd_block is not None and len(rmsd_block) == n, (len(rmsd_block) if rmsd_block is not None else None, n)
    all_rmsd.append(rmsd_block)

    print(f"block {b}: n={n}, clearance median {np.median(clearance):.3f}, "
          f"rmsd median {np.median(rmsd_block):.3f}")

depth_full10 = None  # placeholder, filled per-variant below if needed
depth_all10 = np.concatenate(all_depth10, axis=0)  # (200,10)
depth4 = np.concatenate(all_depth, axis=0)   # (200,4), P4-P7
clearance = np.concatenate(all_clearance)
rmsd = np.concatenate(all_rmsd)
N = depth4.shape[0]
print(f"\nTotal n={N}")

def kmeans2_(X, n_restarts=20, seed=0):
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

def eval_variant(name, depth_cols):
    z_ = (depth_cols - depth_cols.mean(axis=0)) / depth_cols.std(axis=0)
    labels_ = kmeans2_(z_)
    mc0, mc1 = clearance[labels_==0].mean(), clearance[labels_==1].mean()
    chosen_ = 0 if mc0 > mc1 else 1
    rej_ = 1 - chosen_
    rk = rmsd[labels_==chosen_]; rr = rmsd[labels_==rej_]
    u_, p_ = mannwhitneyu(rk, rr, alternative="two-sided")
    print(f"{name}: sizes {( labels_==chosen_).sum()}/{(labels_==rej_).sum()}  "
          f"kept mean={rk.mean():.3f} rejected mean={rr.mean():.3f}  MWU p={p_:.3g}")
    return rk.mean(), rr.mean(), p_

print("\n=== Variant: P4-P7 (original, 4 positions) ===")
eval_variant("P4-P7", depth4)

print("\n=== Variant: P3-P7 (5 positions) ===")
eval_variant("P3-P7", depth_all10[:, [2,3,4,5,6]])

print("\n=== Variant: all 10 positions ===")
eval_variant("all-10", depth_all10)

print("\n=== Baseline: does the shape fingerprint even matter? ===")
print("Split by clearance ALONE (median split, no burial-shape clustering at all):")
med = np.median(clearance)
high = rmsd[clearance >= med]
low = rmsd[clearance < med]
u0, p0 = mannwhitneyu(high, low, alternative="two-sided")
print(f"  high-clearance half (n={len(high)}): mean rmsd {high.mean():.3f}")
print(f"  low-clearance half  (n={len(low)}): mean rmsd {low.mean():.3f}")
print(f"  MWU p={p0:.3g}")

print("\nSplit by clearance ALONE, same group sizes as the real kept/discarded clusters (top/bottom by rank):")
order = np.argsort(-clearance)
n_keep = 106  # match the P4-P7 kept-cluster size for a fair comparison
top_idx = order[:n_keep]
bot_idx = order[n_keep:]
u1, p1 = mannwhitneyu(rmsd[top_idx], rmsd[bot_idx], alternative="two-sided")
print(f"  top-{n_keep}-by-clearance mean rmsd {rmsd[top_idx].mean():.3f}, "
      f"bottom-{N-n_keep} mean rmsd {rmsd[bot_idx].mean():.3f}, MWU p={p1:.3g}")

# ---- z-score + manual k-means k=2 (no sklearn on this node) ----
z = (depth4 - depth4.mean(axis=0)) / depth4.std(axis=0)

def kmeans2(X, n_restarts=20, seed=0):
    rng = np.random.default_rng(seed)
    best_inertia = np.inf
    best_labels = None
    best_centers = None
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
            best_inertia, best_labels, best_centers = inertia, labels, centers
    return best_labels, best_centers

labels, centers = kmeans2(z)
n0, n1 = (labels == 0).sum(), (labels == 1).sum()
print(f"Cluster sizes: {n0} / {n1}")

mean_clear_0 = clearance[labels == 0].mean()
mean_clear_1 = clearance[labels == 1].mean()
print(f"Mean clearance: cluster0={mean_clear_0:.3f} A, cluster1={mean_clear_1:.3f} A")

chosen = 0 if mean_clear_0 > mean_clear_1 else 1
rejected = 1 - chosen
print(f"Oracle-free pick (clash signal, higher mean clearance = less clash): cluster {chosen}")

rmsd_full = rmsd.mean()
rmsd_chosen = rmsd[labels == chosen].mean()
rmsd_rejected = rmsd[labels == rejected].mean()
med_full = np.median(rmsd)
med_chosen = np.median(rmsd[labels == chosen])
med_rejected = np.median(rmsd[labels == rejected])

print(f"\nFull pool (n={N}): mean rmsd {rmsd_full:.3f}, median {med_full:.3f}")
print(f"Chosen cluster (n={(labels==chosen).sum()}): mean rmsd {rmsd_chosen:.3f}, median {med_chosen:.3f}")
print(f"Rejected cluster (n={(labels==rejected).sum()}): mean rmsd {rmsd_rejected:.3f}, median {med_rejected:.3f}")

u, p = mannwhitneyu(rmsd[labels == chosen], rmsd[labels == rejected], alternative="two-sided")
print(f"Mann-Whitney chosen vs rejected rmsd: U={u:.1f} p={p:.4g}")

best_i = np.argmax(clearance)
oracle_i = np.argmin(rmsd)
print(f"\nTop-1 by max clearance overall: rmsd={rmsd[best_i]:.3f} (rank {int((rmsd<rmsd[best_i]).sum())+1}/{N})")
print(f"Oracle best overall: rmsd={rmsd[oracle_i]:.3f}, clearance={clearance[oracle_i]:.3f}, cluster={labels[oracle_i]}")

np.savez("/tmp/combined_cluster_clash_7dyn.npz", depth=depth4, clearance=clearance, rmsd=rmsd, labels=labels)
