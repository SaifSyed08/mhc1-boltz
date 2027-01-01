#!/usr/bin/env python3
"""Spot-check the pasted 4NNX consensus-structure numbers from scratch."""
import sys
import numpy as np
sys.path.insert(0, "scripts")
from score_phosbench import Rec, kabsch, rmsd
from score_state_contrast import peptide_map

ARM = "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214"
RID = "4nnx"

r = Rec(RID, ARM)
ok, msg = r.order_ok()
print("order_ok:", ok, msg)

groove = r.groove_map()
pep = peptide_map(r)
groove_idx = np.array(sorted(groove.values()))
pep_idx = np.array(sorted(pep.values()))
print(f"n_groove_ca={len(groove_idx)} n_pep_ca={len(pep_idx)} n_samples={r.n}")

true = r.true
ref_groove = true[groove_idx]
true_pep = true[pep_idx]

per_sample_rmsd = []
superposed_peps = []
for k in range(r.n):
    mob_groove = r.pred[k][groove_idx]
    T = kabsch(mob_groove, ref_groove)
    sup_pep = T(r.pred[k][pep_idx])
    per_sample_rmsd.append(rmsd(sup_pep, true_pep))
    superposed_peps.append(sup_pep)

per_sample_rmsd = np.array(per_sample_rmsd)
superposed_peps = np.array(superposed_peps)  # (n, n_pep, 3)

mean_of_rmsds = per_sample_rmsd.mean()
oracle_best = per_sample_rmsd.min()
consensus = superposed_peps.mean(axis=0)
consensus_rmsd = rmsd(consensus, true_pep)

print(f"\nmean-of-RMSDs (full ensemble): {mean_of_rmsds:.3f}")
print(f"oracle-best:                   {oracle_best:.3f}")
print(f"consensus-structure RMSD:      {consensus_rmsd:.3f}")
print(f"\nclaimed (pasted): mean=0.710 oracle=0.459 consensus(full,no filter)=0.555")
