#!/usr/bin/env python3
"""Generalize combined_cluster_clash.py (oracle-free burial-shape-cluster + clash-margin
labeling, plus a bond-validity third filter) across every record and family for which a
real, adequately-sized sample pool actually exists on disk -- not just 7DYN.

Survey done before writing this (ssh ls6, listed every val_peptide_rank*.jsonl under
runs/eval_val99/ and runs/*): the ONLY large-n pools are
  - 7cir, 7dyn: 200 each (4 basin blocks x 50) in capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_202612{16..19}
    (the arm's name is a leftover from a different conditioning setup -- it actually scores 7cir/7dyn, not 4nnx/4nny)
  - 4nny, 4nnx: 50 each (1 block) in capeval_zeroshot_4nny-4nnx_s20261214_keyed_3fqB
No 7ciq/7cis pool at n>3 exists anywhere (checked: every other hit is a training-run
validation log with n=3 samples/epoch, unusable for k-means). So this runs the method on
all 4 arms that actually have the sample count to support it -- 2 per family -- not on a
guessed "3 pairs" that the data doesn't support without new GPU compute.

Each arm is tested standalone: cluster its OWN pool on P4-P7 burial shape (no crystal ref),
label the kept cluster by clash clearance AT THE FAMILY'S OWN PHOSPHO POSITION (P6 for
RRFSRSPIRR, P4 for RQASLSISV), then check whether restricting further to bond-length-valid
samples (C-N backbone + OG-P phosphoester, same bands as check_chem_validity.py) lowers
mean rmsd further within the kept cluster.
"""
import sys
import json as _json
import numpy as np
from scipy.stats import mannwhitneyu

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402

CN_MIN, CN_MAX = 1.20, 1.45
OP_MIN, OP_MAX = 1.35, 1.75

#   Checked directly before building this list (build_metadata + peptide_map, not assumed):
#   7ciq has 0 SEP residues (unmodified ladder endpoint, nothing to compute clash clearance
#   against -- excluded). 7cir has SEP at peptide position 3 (P4) only, SER at position 5
#   (P6 unmodified) -- so 7cir's own clash test must run at P4, not P6; the original
#   combined_cluster_clash.py never tested 7cir itself, only used it for the groove frame.
#   7dyn has SEP at BOTH position 3 (P4) AND position 5 (P6) -- doubly phosphorylated, so it
#   supports a test at EITHER position; P6 is the original result, P4 is new here.
#   4nnx has SEP at position 3 (P4); 4nny has 0 SEP (unmodified reference, excluded for the
#   same reason as 7ciq -- no phosphate for the clash signal to measure clearance around).
ARMS = [
    # (family_label, phospho_pos_0idx, target_pid, arm_dirs, frame_pid)
    ("RRFSRSPIRR (P4)", 3, "7cir",
     [f"runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{b}" for b in
      ("20261216", "20261217", "20261218", "20261219")], "7cir"),
    ("RRFSRSPIRR (P6, original result)", 5, "7dyn",
     [f"runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{b}" for b in
      ("20261216", "20261217", "20261218", "20261219")], "7cir"),
    ("RRFSRSPIRR (P4, new)", 3, "7dyn",
     [f"runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{b}" for b in
      ("20261216", "20261217", "20261218", "20261219")], "7cir"),
    ("RQASLSISV (P4)", 3, "4nnx",
     ["runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_3fqB"], "4nnx"),
]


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


def run_arm(family, phospho_pos, pid, arm_dirs, frame_pid):
    # groove frame from frame_pid's own crystal truth, in the first arm dir
    ra0 = SP.Rec(frame_pid, arm_dirs[0])
    ga0 = ra0.groove_map()
    sg = sorted(ga0.keys())
    GA = np.array([ga0[k] for k in sg])
    ref = ra0.true[GA]
    centroid = ref.mean(axis=0)
    _, _, Vt = np.linalg.svd(ref - centroid)
    normal = Vt[-1]

    pa0 = peptide_map(ra0)
    sp_ = sorted(pa0.keys())
    assert sp_ == list(range(len(sp_))), (family, pid, sp_)
    xa0 = ra0.true[np.array([pa0[k] for k in sp_])]
    if float((xa0[phospho_pos] - centroid) @ normal) < 0:
        normal = -normal

    all_depth, all_clearance, all_rmsd, all_valid = [], [], [], []
    for arm in arm_dirs:
        ra = SP.Rec(frame_pid, arm)
        rb = SP.Rec(pid, arm)
        ga = ra.groove_map()
        sgb = sorted(ga.keys())
        assert sgb == sg
        GAb = np.array([ga[k] for k in sgb])

        pa = peptide_map(rb)
        spb = sorted(pa.keys())
        assert spb == list(range(len(spb)))
        PA = np.array([pa[k] for k in spb])

        n = len(rb.pred)
        kab = [SP.kabsch(rb.pred[k][GAb], ref) for k in range(n)]
        Pa = np.stack([kab[k](rb.pred[k][PA]) for k in range(n)])
        depth_all = (Pa - centroid) @ normal
        all_depth.append(depth_all[:, [3, 4, 5, 6]])

        resnum_dump, resolved_dump, name_to_idx = load_pred_meta(pid, rb)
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
        all_clearance.append(clearance)

        rmsd_block = None
        for rank in (0, 1, 2):
            try:
                fh = open(f"{arm}/val_peptide_rank{rank}.jsonl")
            except FileNotFoundError:
                continue
            for line in fh:
                jr = _json.loads(line)
                if jr["record_id"] == pid:
                    rmsd_block = np.array(jr["pep_rmsd"])
                    break
            if rmsd_block is not None:
                break
        assert rmsd_block is not None and len(rmsd_block) == n, (family, pid, arm)
        all_rmsd.append(rmsd_block)

        resnums = [int(resnum_dump[ca]) for ca in PA]
        cn_pairs = []
        for i in range(len(resnums) - 1):
            c_idx = name_to_idx.get((resnums[i], "C"))
            n_idx = name_to_idx.get((resnums[i + 1], "N"))
            if c_idx is not None and n_idx is not None:
                cn_pairs.append((c_idx, n_idx))
        og_idx = name_to_idx.get((p_resnum_actual, "OG"))
        p_idx = p_atom_idx[0]

        valid = np.ones(n, dtype=bool)
        for k in range(n):
            coords = rb.pred[k]
            ok = True
            for c_idx, n_idx in cn_pairs:
                d = np.linalg.norm(coords[c_idx] - coords[n_idx])
                if not (CN_MIN <= d <= CN_MAX):
                    ok = False
                    break
            if ok and og_idx is not None:
                d_op = np.linalg.norm(coords[og_idx] - coords[p_idx])
                if not (OP_MIN <= d_op <= OP_MAX):
                    ok = False
            valid[k] = ok
        all_valid.append(valid)

    depth = np.concatenate(all_depth, axis=0)
    clearance = np.concatenate(all_clearance)
    rmsd = np.concatenate(all_rmsd)
    valid = np.concatenate(all_valid)
    N = depth.shape[0]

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
    mean_clear_0 = clearance[labels == 0].mean()
    mean_clear_1 = clearance[labels == 1].mean()
    chosen = 0 if mean_clear_0 > mean_clear_1 else 1
    rejected = 1 - chosen
    kept_mask = labels == chosen
    rej_mask = labels == rejected

    u, p = mannwhitneyu(rmsd[kept_mask], rmsd[rej_mask], alternative="two-sided")

    print(f"\n=== {family} / {pid} (n={N}) ===")
    print(f"Full pool: mean rmsd {rmsd.mean():.3f}")
    print(f"Kept cluster (n={kept_mask.sum()}): mean rmsd {rmsd[kept_mask].mean():.3f}")
    print(f"Rejected cluster (n={rej_mask.sum()}): mean rmsd {rmsd[rej_mask].mean():.3f}")
    print(f"Mann-Whitney kept vs rejected: U={u:.1f} p={p:.4g}")
    print(f"Bond-valid share: full pool {valid.mean()*100:.1f}%, kept cluster {valid[kept_mask].mean()*100:.1f}%, rejected cluster {valid[rej_mask].mean()*100:.1f}%")

    kv = kept_mask & valid
    ki = kept_mask & ~valid
    if kv.sum() and ki.sum():
        print(f"Within kept cluster: valid (n={kv.sum()}) mean rmsd {rmsd[kv].mean():.3f}, "
              f"invalid (n={ki.sum()}) mean rmsd {rmsd[ki].mean():.3f}")
        if kv.sum() >= 2 and ki.sum() >= 2:
            u2, p2 = mannwhitneyu(rmsd[kv], rmsd[ki], alternative="two-sided")
            print(f"  Mann-Whitney valid vs invalid within kept cluster: U={u2:.1f} p={p2:.4g}")
    elif kv.sum() == kept_mask.sum():
        print("Within kept cluster: ALL samples already bond-valid -- nothing for a bond filter to remove.")
    else:
        print("Within kept cluster: ALL samples bond-invalid -- cannot test (degenerate).")

    return dict(family=family, pid=pid, N=N, full_mean=rmsd.mean(),
                kept_mean=rmsd[kept_mask].mean(), rej_mean=rmsd[rej_mask].mean(), p=p,
                valid_frac_kept=valid[kept_mask].mean())


results = [run_arm(*a) for a in ARMS]

print("\n\n=== SUMMARY ===")
print(f"{'family':<20}{'pid':<8}{'n':<6}{'full':<8}{'kept':<8}{'rej':<8}{'p':<12}{'valid% in kept'}")
for r in results:
    print(f"{r['family']:<20}{r['pid']:<8}{r['N']:<6}{r['full_mean']:<8.3f}{r['kept_mean']:<8.3f}"
          f"{r['rej_mean']:<8.3f}{r['p']:<12.4g}{r['valid_frac_kept']*100:.1f}%")
