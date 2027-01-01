#!/usr/bin/env python3
"""Stack the SEP4-Arg5 intra-peptide salt-bridge signal on top of the existing
oracle-free cluster+clash selector (combined_cluster_clash.py, RESULT_oracle_free_
cluster_plus_clash.md), to check the "0.959 -> 0.751 -> 0.667 A" claim in the ledger.

This feature (phosphate-O to Arg-guanidinium-N minimum distance) is the SAME kind
of feature flagged in run-hygiene-rules.md as "phos_arg_any" -- REJECTED there as
a standalone ranker because a raw minimum conflates a real salt bridge with a
steric clash (its top sample was 1.99 A vs the crystal's real 3.32 A). A near-
identical 1.992 A contact was independently found and called "a fabricated salt
bridge that does not exist in the crystal" in RESULT_near7cir_clustering.md (7CIR's
own real SEP4-Arg5 distance is 6.199 A -- not engaged at all).

So this script computes BOTH:
  (a) naive "engaged" = distance < 4.0 A (matches the ledger's stated definition)
  (b) physically gated "engaged" = 2.5 A <= distance < 4.0 A (excludes the clash
      zone below a real salt bridge's plausible minimum)
and reports both, to see whether the claimed improvement survives gating out
clash-contaminated contacts.
"""
import sys
import json
import numpy as np
from scipy.stats import mannwhitneyu, pearsonr, spearmanr

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402

ROOT = "runs/eval_val99"
BLOCKS = ["20261216", "20261217", "20261218", "20261219"]
PID = "7dyn"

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
d_true_p6_sign = float((xa0[5] - centroid) @ normal)
if d_true_p6_sign < 0:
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
all_saltdist = []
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
    all_depth.append(depth_all[:, [3, 4, 5, 6]])

    resnum_dump, resolved_dump, name_to_idx = load_pred_meta(PID, rb)

    p6_ca_dumpidx = PA[5]
    p6_resnum = int(resnum_dump[p6_ca_dumpidx])
    sep6_atoms = ["P", "O1P", "O2P", "O3P"]
    p6_atom_idx = [name_to_idx[(p6_resnum, a)] for a in sep6_atoms]
    other_mask = (resnum_dump != p6_resnum) & resolved_dump
    other_idx = np.where(other_mask)[0]

    p4_ca_dumpidx = PA[3]
    p4_resnum = int(resnum_dump[p4_ca_dumpidx])
    arg5_ca_dumpidx = PA[4]
    arg5_resnum = int(resnum_dump[arg5_ca_dumpidx])
    sep4_p_atoms = ["O1P", "O2P", "O3P"]
    arg5_n_atoms = ["NH1", "NH2", "NE"]
    try:
        p4_idx = [name_to_idx[(p4_resnum, a)] for a in sep4_p_atoms]
        arg5_idx = [name_to_idx[(arg5_resnum, a)] for a in arg5_n_atoms
                    if (arg5_resnum, a) in name_to_idx]
        assert len(arg5_idx) > 0
    except KeyError as e:
        print(f"!! block {b}: missing atom for salt-bridge calc: {e}")
        raise

    clearance = np.zeros(n)
    saltdist = np.zeros(n)
    for k in range(n):
        coords = rb.pred[k]
        other_coords = coords[other_idx]
        dmins = [np.linalg.norm(other_coords - coords[ai], axis=1).min() for ai in p6_atom_idx]
        clearance[k] = min(dmins)
        p4_coords = coords[p4_idx]
        arg5_coords = coords[arg5_idx]
        dsalt = np.linalg.norm(p4_coords[:, None, :] - arg5_coords[None, :, :], axis=-1)
        saltdist[k] = dsalt.min()
    all_clearance.append(clearance)
    all_saltdist.append(saltdist)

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
    print(f"block {b}: n={n}, clearance median {np.median(clearance):.3f}, "
          f"saltdist median {np.median(saltdist):.3f}, rmsd median {np.median(rmsd_block):.3f}")

depth = np.concatenate(all_depth, axis=0)
clearance = np.concatenate(all_clearance)
saltdist = np.concatenate(all_saltdist)
rmsd = np.concatenate(all_rmsd)
N = depth.shape[0]
print(f"\nTotal n={N}")
print(f"Overall rmsd: mean={rmsd.mean():.3f} median={np.median(rmsd):.3f} "
      f"max={rmsd.max():.3f} n(>2.0 A)={int((rmsd > 2.0).sum())} n(>1.5 A)={int((rmsd > 1.5).sum())}")

z = (depth - depth.mean(axis=0)) / depth.std(axis=0)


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
mean_clear_0 = clearance[labels == 0].mean()
mean_clear_1 = clearance[labels == 1].mean()
chosen = 0 if mean_clear_0 > mean_clear_1 else 1
print(f"\nCluster sizes: {(labels==0).sum()}/{(labels==1).sum()}, chosen=cluster{chosen}")

kept_mask = labels == chosen
n_kept = kept_mask.sum()
rmsd_kept = rmsd[kept_mask]
salt_kept = saltdist[kept_mask]
print(f"Kept cluster: n={n_kept}, mean rmsd={rmsd_kept.mean():.3f}, median={np.median(rmsd_kept):.3f}")
u0, p0 = mannwhitneyu(rmsd_kept, rmsd[~kept_mask], alternative="two-sided")
print(f"  (sanity check vs combined_cluster_clash.py: chosen vs rejected p={p0:.4g}, "
      f"rejected mean={rmsd[~kept_mask].mean():.3f} -- should match RESULT_oracle_free_cluster_plus_clash.md's 0.751/1.194)")

rho_full, p_full = spearmanr(saltdist, rmsd)
r_full, pr_full = pearsonr(saltdist, rmsd)
rho_kept, p_kept = spearmanr(salt_kept, rmsd_kept)
r_kept, pr_kept = pearsonr(salt_kept, rmsd_kept)
print(f"\nFull pool (n={N}): saltdist vs rmsd  spearman rho={rho_full:.3f} (p={p_full:.4g})  "
      f"pearson r={r_full:.3f} (p={pr_full:.4g})")
print(f"Kept cluster (n={n_kept}): saltdist vs rmsd  spearman rho={rho_kept:.3f} (p={p_kept:.4g})  "
      f"pearson r={r_kept:.3f} (p={pr_kept:.4g})")

print(f"\nSalt distance distribution in kept cluster: min={salt_kept.min():.3f} "
      f"p25={np.percentile(salt_kept,25):.3f} median={np.median(salt_kept):.3f} "
      f"p75={np.percentile(salt_kept,75):.3f} max={salt_kept.max():.3f}")
print(f"Crystal reference (7CIR real SEP4-Arg5, O3P-NE): 3.321 A (plausible salt bridge)")
print(f"n(kept cluster) with saltdist < 2.5 A (clash zone, not a real bond): "
      f"{int((salt_kept < 2.5).sum())}")

for label, lo, hi in [("naive (<4.0 A, matches ledger claim)", 0.0, 4.0),
                       ("physically gated (2.5-4.0 A, excludes clash zone)", 2.5, 4.0)]:
    eng_mask = (salt_kept >= lo) & (salt_kept < hi)
    dis_mask = ~eng_mask
    n_eng = eng_mask.sum()
    n_dis = dis_mask.sum()
    if n_eng < 3 or n_dis < 3:
        print(f"\n{label}: n_engaged={n_eng}, n_other={n_dis} -- too few for a test")
        continue
    rmsd_eng = rmsd_kept[eng_mask]
    rmsd_dis = rmsd_kept[dis_mask]
    u, p = mannwhitneyu(rmsd_eng, rmsd_dis, alternative="two-sided")
    print(f"\n{label}:")
    print(f"  engaged n={n_eng}: mean rmsd={rmsd_eng.mean():.3f}, median={np.median(rmsd_eng):.3f}")
    print(f"  other   n={n_dis}: mean rmsd={rmsd_dis.mean():.3f}, median={np.median(rmsd_dis):.3f}")
    print(f"  Mann-Whitney p={p:.4g}")
    # how many engaged samples ALSO have a separately-known clash (clearance < 3.0 A)?
    clash_overlap = int(((clearance[kept_mask])[eng_mask] < 3.0).sum())
    print(f"  of these {n_eng} engaged samples, {clash_overlap} ALSO have P6 clearance < 3.0 A (a separate clash)")

np.savez("/tmp/combine_salt_bridge_cluster.npz", depth=depth, clearance=clearance,
         saltdist=saltdist, rmsd=rmsd, labels=labels, chosen=chosen)
print("\nsaved /tmp/combine_salt_bridge_cluster.npz")
