import sys, json
sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import numpy as np
import score_state_contrast as S

root = "runs/eval_val99"
arm0 = f"{root}/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216"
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
xa0 = ra0.true[np.array([pa0[k] for k in sp])]
P6_COL = 5
d_true_p6 = float((xa0[P6_COL] - centroid) @ normal)
if d_true_p6 < 0:
    normal = -normal

out = {
    "groove_ca": ref.tolist(),
    "centroid": centroid.tolist(),
    "normal": normal.tolist(),
    "peptide_ca": xa0.tolist(),
    "p6_col": P6_COL,
}
with open("/tmp/depth_geom_7cir.json", "w") as f:
    json.dump(out, f)
print("groove n=", len(ref), "peptide n=", len(xa0))
print("depth p6 (should be positive):", float((xa0[P6_COL]-centroid)@normal))
