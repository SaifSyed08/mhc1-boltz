#!/usr/bin/env python3
"""Prospective test: does P6-depth-low retrieve 7DYN's own true state on the
7DYN-conditioned samples, using the EXACT SAME frame/plane/normal fit from the
7CIR-conditioned analysis (not refit), so this is a genuine out-of-sample check,
not a second curve-fit."""
import sys
sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import numpy as np                                     # noqa: E402
import score_state_contrast as S                        # noqa: E402

blocks = ["20261216", "20261217", "20261218", "20261219"]
root = "runs/eval_val99"
arm0 = f"{root}/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{blocks[0]}"
ra0 = S.Rec("7cir", arm0)
rb0 = S.Rec("7dyn", arm0)
ga, gb = ra0.groove_map(), rb0.groove_map()
sg = sorted(set(ga) & set(gb))
GA = np.array([ga[k] for k in sg])
ref = ra0.true[GA]

centroid = ref.mean(axis=0)
_, _, Vt = np.linalg.svd(ref - centroid)
normal = Vt[-1]

pa0 = S.peptide_map(ra0)
sp = sorted(pa0.keys())
assert sp == list(range(10))
P6_COL = 5

xa0 = ra0.true[np.array([pa0[k] for k in sp])]
d_true_p6_cir = float((xa0[P6_COL] - centroid) @ normal)
if d_true_p6_cir < 0:
    normal = -normal
    d_true_p6_cir = -d_true_p6_cir
print(f"7CIR crystal P6 depth (fixed positive, same convention as before): {d_true_p6_cir:.3f} A")

pb0 = S.peptide_map(rb0)
spb = sorted(pb0.keys())
xb0_atoms = np.array([pb0[k] for k in spb])
xb0 = rb0.true[xb0_atoms]
# map 7dyn's own local positions onto the SAME 0..9 column convention
assert spb == list(range(10)), spb
d_true_p6_dyn = float((xb0[P6_COL] - centroid) @ normal)
print(f"7DYN crystal P6 depth (same frame, same normal, NOT re-fit): {d_true_p6_dyn:.3f} A")
print(f"  (7DYN's own truth should sit LOW if the sign generalises)")

all_p6_depth, all_BB = [], []
for b in blocks:
    arm = f"{root}/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{b}"
    ra, rb = S.Rec("7cir", arm), S.Rec("7dyn", arm)
    for r in (ra, rb):
        ok, msg = r.order_ok()
        if not ok:
            raise RuntimeError(f"{r.pid}: {msg}")
    pb = S.peptide_map(rb)
    spb_b = sorted(pb.keys())
    assert spb_b == list(range(10))
    PB = np.array([pb[k] for k in spb_b])

    gb_b = rb.groove_map()
    sg_b = sorted(set(ga) & set(gb_b))  # ga fixed from block0's 7cir Rec; recompute per block's own 7cir groove too
    ga_b = ra.groove_map()
    sg_b = sorted(set(ga_b) & set(gb_b))
    assert sg_b == sg
    GB_b = np.array([gb_b[k] for k in sg_b])

    n = len(rb.pred)
    # Kabsch-fit 7DYN's OWN samples via ITS OWN groove onto the SAME shared ref
    # (ra.true groove), exactly mirroring cross_error_matrix.matrix's "BA/BB" construction.
    Pb = np.stack([S.kabsch(rb.pred[k][GB_b], ref)(rb.pred[k][PB]) for k in range(n)])
    depth_b = (Pb - centroid) @ normal
    all_p6_depth.append(depth_b[:, P6_COL])

    TB = S.kabsch(rb.true[GB_b], ref)
    xb = TB(rb.true[PB])
    BB = np.array([float(S.rmsd(Pb[k], xb)) for k in range(n)])
    all_BB.append(BB)
    print(f"  {b}: n={n}")

p6_depth_dyn = np.concatenate(all_p6_depth)
BB = np.concatenate(all_BB)
np.savez("/tmp/depth_dyn_retrieval.npz", p6_depth=p6_depth_dyn, BB=BB)
print(f"\np6_depth (7dyn-conditioned): mean {p6_depth_dyn.mean():.3f} "
      f"range [{p6_depth_dyn.min():.3f},{p6_depth_dyn.max():.3f}]")
print(f"BB (rmsd to 7DYN's own truth): mean {BB.mean():.3f} "
      f"range [{BB.min():.3f},{BB.max():.3f}]")
