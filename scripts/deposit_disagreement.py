"""Deposit-vs-deposit peptide RMSD for the RRFSRSPIRR records.

7CIQ, 7CIR and 7DYN are the same 10-mer in the same heavy chain (0 substitutions
over 276 residues). If the model scores 2.4 A against 7CIQ and 0.78 A against
7DYN, the deposits themselves must disagree. This measures that directly.
"""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, "scripts")
from structio import GROOVE_180, kabsch_apply
from protenix_score import deposit

sel = json.load(open("data/chain_selection.json"))
struct = pathlib.Path("data/processed/structures")
recs = ["7CIQ", "7CIR", "7CIS", "7DYN"]
dep = {}
for r in recs:
    try:
        dep[r] = deposit(r, sel, struct)
    except Exception as e:
        print(f"skip {r}: {e}")

def pep_rmsd(a, b):
    ga = [p for p in a["groove_pos"] if p < GROOVE_180]
    gb = [p for p in b["groove_pos"] if p < GROOVE_180]
    common_g = sorted(set(ga) & set(gb))
    ia = {p: k for k, p in enumerate(a["groove_pos"])}
    ib = {p: k for k, p in enumerate(b["groove_pos"])}
    fa = np.array([a["groove_ca"][ia[p]] for p in common_g])
    fb = np.array([b["groove_ca"][ib[p]] for p in common_g])
    pa_pos = list(a["pep_pos"]); pb_pos = list(b["pep_pos"])
    n = min(len(pa_pos), len(pb_pos))
    pa = np.array(a["pep_ca"][:n]); pb = np.array(b["pep_ca"][:n])
    moved = kabsch_apply(fa, fb, pa)
    d = np.linalg.norm(moved - pb, axis=1)
    return float(np.sqrt((d**2).mean())), d, len(common_g), n

print("DEPOSIT vs DEPOSIT, peptide CA RMSD in the 180-CA groove frame\n")
print(f"{'pair':<16}{'groove':>7}{'nPep':>6}{'RMSD':>7}   per-residue")
done = set()
for a in recs:
    for b in recs:
        if a >= b or a not in dep or b not in dep:
            continue
        rms, d, ng, n = pep_rmsd(dep[a], dep[b])
        print(f"{a+'/'+b:<16}{ng:>7}{n:>6}{rms:>7.2f}   " + " ".join(f"{x:5.2f}" for x in d))
