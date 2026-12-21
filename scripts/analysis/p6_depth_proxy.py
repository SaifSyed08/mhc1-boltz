#!/usr/bin/env python3
"""Follow-up 3 (PREREG_p6_burial_followups.md): crude depth proxies, no SASA.
P6 Ca depth = signed distance from the least-squares plane fit to the groove Ca
cloud (A's own truth groove, the fixed frame cluster_near7cir.py already uses).
Mean peptide depth = same signed distance averaged over all 10 peptide positions.
Sign fixed so 7CIR's own crystal P6 is positive (matches burial's "higher=more buried")."""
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
ref = ra0.true[GA]   # groove Ca cloud in the shared frame -- fixed, same every block

centroid = ref.mean(axis=0)
_, _, Vt = np.linalg.svd(ref - centroid)
normal = Vt[-1]   # smallest-variance direction = plane normal

pa0 = S.peptide_map(ra0)
sp = sorted(pa0.keys())
print(f"peptide local positions (0-indexed): {sp}")
assert sp == list(range(10)), "position indexing assumption violated -- stop"
P6_COL = 5   # 0-indexed column 5 = 1-indexed position 6

xa0 = ra0.true[np.array([pa0[k] for k in sp])]
d_true_p6 = float((xa0[P6_COL] - centroid) @ normal)
if d_true_p6 < 0:
    normal = -normal
    d_true_p6 = -d_true_p6
print(f"7CIR crystal P6 signed depth (fixed to be positive): {d_true_p6:.3f} A")

all_p6_depth, all_mean_depth = [], []
for b in blocks:
    arm = f"{root}/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{b}"
    ra, rb = S.Rec("7cir", arm), S.Rec("7dyn", arm)
    for r in (ra, rb):
        ok, msg = r.order_ok()
        if not ok:
            raise RuntimeError(f"{r.pid}: {msg}")
    ga_b, gb_b = ra.groove_map(), rb.groove_map()
    sg_b = sorted(set(ga_b) & set(gb_b))
    assert sg_b == sg, "groove set differs across blocks -- stop"
    GA_b = np.array([ga_b[k] for k in sg_b])
    ref_b = ra.true[GA_b]
    assert np.allclose(ref_b, ref), "groove truth differs across blocks -- stop"

    pa = S.peptide_map(ra)
    sp_b = sorted(pa.keys())
    assert sp_b == sp
    PA = np.array([pa[k] for k in sp_b])

    n = len(ra.pred)
    Pa = np.stack([S.kabsch(ra.pred[k][GA_b], ref)(ra.pred[k][PA]) for k in range(n)])
    depth_all = (Pa - centroid) @ normal   # (n, 10)
    all_p6_depth.append(depth_all[:, P6_COL])
    all_mean_depth.append(depth_all.mean(axis=1))
    print(f"  {b}: n={n}")

p6_depth = np.concatenate(all_p6_depth)
mean_depth = np.concatenate(all_mean_depth)
np.savez("/tmp/depth_proxy.npz", p6_depth=p6_depth, mean_depth=mean_depth)
print(f"\np6_depth: mean {p6_depth.mean():.3f} range [{p6_depth.min():.3f},{p6_depth.max():.3f}]")
print(f"mean_depth: mean {mean_depth.mean():.3f} range [{mean_depth.min():.3f},{mean_depth.max():.3f}]")
