#!/usr/bin/env python3
"""Does OpenMM energy (e_before, raw clash severity; e_after, post-minimization; or
minimization non-convergence) line up with the project's established chemical-validity
check (peptide backbone C(i)-N(i+1) bond length, 1.20-1.45 A, canonical 1.33 A), computed
directly on each RAW Boltz sample (same check scripts/check_chem_validity.py uses on PDB
output, applied here directly to the .npz coords via score_phosbench.Rec)?

Point: even if energy doesn't track RMSD-to-truth, it might still flag samples whose raw
geometry is broken (chain breaks, clashes) -- a different, still useful, question.
"""
import json
import sys

import numpy as np
from scipy.stats import pointbiserialr, spearmanr

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_phosbench as SP  # noqa: E402
from openmm_minimize import build_metadata  # noqa: E402

CN_MIN, CN_MAX = 1.20, 1.45
ARM = "runs/eval_val99/conf_real_20261216"  # local mirror not present; recompute via Rec needs LS6 data
BASE = "runs/eval_val99/conf_real_20261216"

def chem_check_all_samples(pid):
    ra = SP.Rec(pid, ARM)
    n = ra.n_kept
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(pid)
    resname_dump = [None] * n
    reschain_dump = np.full(n, -1, dtype=np.int64)
    resnum_dump = np.full(n, -1, dtype=np.int64)
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            resname_dump[dump_i] = rn[atom_res[src_i]]
            reschain_dump[dump_i] = atom_chain[src_i]
            resnum_dump[dump_i] = atom_res[src_i]
    an_dump = [None] * n
    for src_i, dump_i in enumerate(ra.remap):
        if dump_i >= 0:
            an_dump[dump_i] = ra.an[src_i]

    # identify peptide chain: the chain with 8-12 residues (same rule as check_chem_validity.py)
    chain_resnums = {}
    for i in range(n):
        chain_resnums.setdefault(int(reschain_dump[i]), set()).add(int(resnum_dump[i]))
    pep_chain = None
    for c, rs in chain_resnums.items():
        if 8 <= len(rs) <= 12:
            pep_chain = c
            break
    assert pep_chain is not None, f"no peptide chain found for {pid}: {[(c, len(rs)) for c, rs in chain_resnums.items()]}"
    pep_resnums = sorted(chain_resnums[pep_chain])

    name_to_idx = {}
    for i in range(n):
        if int(reschain_dump[i]) == pep_chain:
            name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i

    n_samples = ra.pred.shape[0]
    max_bond_dev = np.zeros(n_samples)  # max |deviation from 1.33A| across all backbone bonds, in A
    n_violations = np.zeros(n_samples, dtype=int)
    for s in range(n_samples):
        coords = ra.pred[s]  # Angstrom
        devs = []
        viol = 0
        for i in range(len(pep_resnums) - 1):
            r0, r1 = pep_resnums[i], pep_resnums[i + 1]
            ci = name_to_idx.get((r0, "C"))
            ni = name_to_idx.get((r1, "N"))
            if ci is None or ni is None:
                continue
            d = np.linalg.norm(coords[ci] - coords[ni])
            devs.append(abs(d - 1.33))
            if not (CN_MIN <= d <= CN_MAX):
                viol += 1
        max_bond_dev[s] = max(devs) if devs else np.nan
        n_violations[s] = viol
    return max_bond_dev, n_violations, n_samples

for pid in ("7cir", "7dyn"):
    with open(f"{BASE}/openmm_energy_{pid}.json") as f:
        edata = json.load(f)
    results = edata["results"]
    e_after = np.array([r["e_after"] for r in results])
    e_before = np.array([r["e_before"] for r in results])
    sample_idx = np.array([r["sample"] for r in results])

    max_dev, n_viol, n_samples = chem_check_all_samples(pid)
    dev_sub = max_dev[sample_idx]
    viol_sub = n_viol[sample_idx]
    intact = (viol_sub == 0)

    print(f"\n=== {pid} ===  n_samples={n_samples}  intact={intact.sum()}/{len(intact)}")

    median_e = np.median(e_after)
    mad = np.median(np.abs(e_after - median_e))
    bad_mask = (~np.isfinite(e_after)) | (e_after > 0) | (np.abs(e_after - median_e) > 50 * max(mad, 1))
    print(f"minimization-failed samples: {sample_idx[bad_mask].tolist()}, "
          f"of which chemically intact: {intact[bad_mask].sum()}/{bad_mask.sum()}")

    # e_before vs chemical badness (max bond deviation) -- does raw clash energy track backbone breakage?
    rho_before, p_before = spearmanr(e_before, dev_sub)
    print(f"Spearman(e_before, max_backbone_bond_dev): rho={rho_before:.4f} p={p_before:.4g}")

    # point-biserial: e_before vs intact (binary)
    rpb, p_pb = pointbiserialr(intact.astype(int), e_before)
    print(f"point-biserial(intact, e_before): r={rpb:.4f} p={p_pb:.4g}  "
          f"(mean e_before intact={e_before[intact].mean():.1f}, broken={e_before[~intact].mean():.1f})")

    rho_after, p_after = spearmanr(e_after[~bad_mask], dev_sub[~bad_mask])
    print(f"Spearman(e_after, max_backbone_bond_dev) [good minimizations only]: rho={rho_after:.4f} p={p_after:.4g}")

    # does minimization failure predict chemical brokenness specifically (not just RMSD)?
    print(f"intact rate among minimization-good samples: {intact[~bad_mask].mean():.3f} "
          f"({intact[~bad_mask].sum()}/{(~bad_mask).sum()})")
    print(f"intact rate among minimization-failed samples: {intact[bad_mask].mean() if bad_mask.sum() else float('nan'):.3f} "
          f"({intact[bad_mask].sum()}/{bad_mask.sum()})")
