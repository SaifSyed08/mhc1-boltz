import sys, json, glob
sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import numpy as np
import score_phosbench as SP
from openmm_minimize import build_metadata
from scipy.stats import spearmanr

ARM = "runs/clashguid_pilot_w0_p6"
RID = "7dyn"

ra = SP.Rec(RID, ARM)
n = ra.n_kept
d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(RID)
resname_dump = [None] * n
reschain_dump = np.full(n, -1, dtype=np.int64)
resnum_dump = np.full(n, -1, dtype=np.int64)
resolved_dump = np.zeros(n, dtype=bool)
an_dump = [None] * n
for src_i, dump_i in enumerate(ra.remap):
    if dump_i >= 0:
        resname_dump[dump_i] = rn[atom_res[src_i]]
        reschain_dump[dump_i] = atom_chain[src_i]
        resnum_dump[dump_i] = atom_res[src_i]
        resolved_dump[dump_i] = ra.resolved[src_i]
        an_dump[dump_i] = ra.an[src_i]

chain_resnums = {}
for i in range(n):
    chain_resnums.setdefault(int(reschain_dump[i]), set()).add(int(resnum_dump[i]))
pep_chain = None
for c, rs in chain_resnums.items():
    if 8 <= len(rs) <= 12:
        pep_chain = c
        break
pep_resnums_sorted = sorted(chain_resnums[pep_chain])
pos_to_resnum = {pos + 1: rnum for pos, rnum in enumerate(pep_resnums_sorted)}
p6_resnum = pos_to_resnum[6]

name_to_idx = {}
for i in range(n):
    name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i

phos_names = ("P", "O1P", "O2P", "O3P")
phos_idx = [name_to_idx[(p6_resnum, nm)] for nm in phos_names if (p6_resnum, nm) in name_to_idx]
print("P6 resnum:", p6_resnum, "phosphate atoms found:", [an_dump[i] for i in phos_idx])

other_mask_base = (resnum_dump != p6_resnum) & resolved_dump

# per-sample clash clearance (min dist of P6 phosphate to rest of THAT sample's own atoms)
n_samples = ra.pred.shape[0]
clearances = []
closest_info = []
for k in range(n_samples):
    coords = ra.pred[k]
    phos_pos = coords[phos_idx]
    other_idx = np.where(other_mask_base)[0]
    other_pos = coords[other_idx]
    d_all = np.linalg.norm(phos_pos[:, None, :] - other_pos[None, :, :], axis=-1)
    j = np.unravel_index(np.argmin(d_all), d_all.shape)
    clearances.append(float(d_all.min()))
    orig_i = other_idx[j[1]]
    closest_info.append((an_dump[phos_idx[j[0]]], int(reschain_dump[orig_i]), int(resnum_dump[orig_i]),
                          resname_dump[orig_i], an_dump[orig_i]))

# pep_rmsd for these same 20 samples, same arm/record, rank0 file (per earlier finding: each rank is its own independent replicate; use rank0 consistently)
with open(f"{ARM}/val_peptide_rank0.jsonl") as f:
    for line in f:
        r = json.loads(line)
        if r.get("record_id") == RID:
            pep_rmsd = r["pep_rmsd"]
            break

print("n_samples:", n_samples, "n_rmsd:", len(pep_rmsd))
rho, p = spearmanr(clearances, pep_rmsd[:n_samples])
print(f"Spearman(clash_clearance, pep_rmsd) = {rho:.3f}, p={p:.4f}")

print("\nper-sample: clearance | pep_rmsd | closest contact")
for k in range(n_samples):
    tag = "CLASH" if clearances[k] < 3.0 else "clear"
    print(f"  #{k:2d}  clearance={clearances[k]:6.3f} A  rmsd={pep_rmsd[k]:6.3f}  [{tag}]  closest: {closest_info[k]}")
