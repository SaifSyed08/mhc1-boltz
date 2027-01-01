#!/usr/bin/env python3
"""Pool the two non-keyed (hydra-default-noise) 50-sample regime-check blocks to
N=100 and compute E[min-of-K] via resampling-without-replacement, same estimator
bestofn_curve.py uses, applied to the coords.npz AA (distance-to-7CIR) arrays
instead of the jsonl pep_rmsd pool, since this harness path dumps coords.npz."""
import sys
sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import numpy as np                       # noqa: E402
from cluster_near7cir import block_data  # noqa: E402

KS = [1, 2, 3, 5, 10, 20, 50, 100]
DRAWS = 5000

arms = [
    "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_unkeyed_regimecheck_a",
    "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_unkeyed_regimecheck_b",
]
AA = np.concatenate([block_data(a, "7cir", "7dyn")["AA"] for a in arms])
N = len(AA)
print(f"pooled N={N}, 7CIR AA (dist-to-truth) range [{AA.min():.3f}, {AA.max():.3f}], mean {AA.mean():.3f}")

rng = np.random.default_rng(0)
print(f"\n{'K':>4}  {'E[min]':>8}")
curve = {}
for K in KS:
    if K > N:
        continue
    if K == N:
        curve[K] = float(AA.min())
    else:
        mins = np.empty(DRAWS)
        for d in range(DRAWS):
            idx = rng.choice(N, size=K, replace=False)
            mins[d] = AA[idx].min()
        curve[K] = float(mins.mean())
    print(f"{K:4d}  {curve[K]:8.3f}")

print(f"\n7CIR E[best-of-100], THIS regime (hydra-default noise, N=100 pooled): {curve.get(100, float('nan')):.3f} A")
print(f"vs Dec 8 (hydra eval path, pretrained K=100, pep_rmsd metric):          1.838 A")
print(f"vs Dec 16 (BOLTZ_KEYED_NOISE=1, N=200, AA metric, same K=100 subsample): 0.965 A")
