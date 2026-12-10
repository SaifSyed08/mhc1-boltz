"""Same-state P6 control from the EPR family.

The zhao family could only give n=1 same-state pair. The EPR family gives five
deposits of EPRSPSHSM in HLA-B*07 with a sequence-identical heavy chain, ALL
carrying an unmodified SER at P6 -- the chemistry in this family varies at P4.
So every pair here is a same-state pair, and the spread among them is the
crystal-to-crystal variation the zhao buried-vs-exposed gap has to beat.

7S79 and 7S7D are excluded: pser_sasa.py reports HIS at their P6, i.e. their
residue numbering is offset relative to the others, so a position-6 comparison
would not be a register match.
"""
import json, pathlib, sys, itertools
import numpy as np
sys.path.insert(0, "scripts")
from structio import GROOVE_180, kabsch_apply
from protenix_score import deposit

CLUSTER = {"7RZD": "A", "7RZJ": "A", "7S8F": "B", "7S8A": "B", "7S8E": "B"}
sel = json.load(open("data/chain_selection.json"))
struct = pathlib.Path("data/processed/structures")
dep = {}
for r in CLUSTER:
    try:
        dep[r] = deposit(r, sel, struct)
    except Exception as e:
        print(f"skip {r}: {e}")

def pep_dev(a, b):
    ia = {p: k for k, p in enumerate(a["groove_pos"])}
    ib = {p: k for k, p in enumerate(b["groove_pos"])}
    g = sorted(set(p for p in a["groove_pos"] if p < GROOVE_180)
               & set(p for p in b["groove_pos"] if p < GROOVE_180))
    fa = np.array([a["groove_ca"][ia[p]] for p in g])
    fb = np.array([b["groove_ca"][ib[p]] for p in g])
    n = min(len(a["pep_pos"]), len(b["pep_pos"]))
    moved = kabsch_apply(fa, fb, np.array(a["pep_ca"][:n]))
    d = np.linalg.norm(moved - np.array(b["pep_ca"][:n]), axis=1)
    return float(np.sqrt((d**2).mean())), d

print("EPR family, deposit vs deposit, 180-CA groove frame")
print("ALL five carry an unmodified SER at P6 -- every pair is a same-state pair\n")
print(f"{'pair':<14}{'clusters':<11}{'RMSD':>7}{'P6 dev':>8}{'max':>7}  worst")
same_cl, diff_cl, p6s = [], [], []
for a, b in itertools.combinations(sorted(dep), 2):
    rms, d = pep_dev(dep[a], dep[b])
    cl = f"{CLUSTER[a]}/{CLUSTER[b]}"
    imax = int(np.argmax(d))
    print(f"{a+'/'+b:<14}{cl:<11}{rms:>7.2f}{d[5]:>8.2f}{d[imax]:>7.2f}  P{imax+1}")
    p6s.append(d[5])
    (same_cl if CLUSTER[a] == CLUSTER[b] else diff_cl).append(d[5])

print(f"\nSAME-STATE P6 CA spread across {len(p6s)} pairs: "
      f"{min(p6s):.2f} to {max(p6s):.2f} A")
print(f"  within the same conformational cluster : n={len(same_cl)}  "
      f"{min(same_cl):.2f}-{max(same_cl):.2f}")
print(f"  across clusters (still same chemistry) : n={len(diff_cl)}  "
      f"{min(diff_cl):.2f}-{max(diff_cl):.2f}")
print("\nCOMPARISON with the zhao claim:")
print("  zhao cross-state P6 burial gap (the claim)     : 0.251 burial units")
print("  EPR same-state P6 burial spread (this control) : 0.258 burial units")
print("  zhao cross-state P6 CA, 10-mers                : 5.61-6.77 A")
print(f"  EPR same-state P6 CA, all pairs                : {min(p6s):.2f}-{max(p6s):.2f} A")
