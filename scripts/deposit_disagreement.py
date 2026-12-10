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

# ---------------------------------------------------------------------------
# GROUPED ANALYSIS, added 2026-12-10.
#
# The question the pairwise table cannot answer on its own: is the P6 movement
# a phosphorylation effect, or is it crystal-to-crystal variation that happens
# to land at P6? Group the pairs by whether the two deposits AGREE on P6's
# modification state. If P6 moves most when the state differs, and not
# otherwise, the movement is the chemistry.
#
# P6 modification state (reports/RESULT_sasa.md): 7CIQ SER, 7CIR SER,
# 7DYN SEP, 7CIS SEP. Note 7CIR carries SEP at P4, not P6 -- it belongs in the
# unphosphorylated-P6 group, and getting that wrong inverts the result.
P6_STATE = {"7CIQ": "SER", "7CIR": "SER", "7DYN": "SEP", "7CIS": "SEP"}
TEN_MERS = {"7CIQ", "7CIR", "7DYN"}  # 7CIS is a 9-mer: register unverified

if __name__ == "__main__":
    pairs = []
    for a in recs:
        for b in recs:
            if a >= b or a not in dep or b not in dep:
                continue
            rms, d, ng, n = pep_rmsd(dep[a], dep[b])
            pairs.append((a, b, rms, d))

    print("\n" + "=" * 74)
    print(" P6 CA displacement between deposits, grouped by P6 modification state")
    print("=" * 74)
    print(f"{'pair':<14}{'P6 state':<14}{'P6 dev':>8}{'max dev':>9}  worst position")
    for a, b, rms, d in pairs:
        same = P6_STATE[a] == P6_STATE[b]
        tag = f"{P6_STATE[a]}/{P6_STATE[b]}" + ("  same" if same else "  DIFF")
        p6 = d[5]
        imax = int(np.argmax(d))
        print(f"{a+'/'+b:<14}{tag:<14}{p6:>8.2f}{d[imax]:>9.2f}  P{imax+1}"
              + ("  <- P6 is the maximum" if imax == 5 else ""))

    for label, keep in (("all four records", set(recs)),
                        ("10-mers only (register verified)", TEN_MERS)):
        sub = [(a, b, r, d) for a, b, r, d in pairs if a in keep and b in keep]
        same = [d[5] for a, b, r, d in sub if P6_STATE[a] == P6_STATE[b]]
        diff = [d[5] for a, b, r, d in sub if P6_STATE[a] != P6_STATE[b]]
        print(f"\n  {label}:")
        print(f"    same P6 state  n={len(same)}  P6 dev " +
              (f"{min(same):.2f}-{max(same):.2f}" if same else "--"))
        print(f"    diff P6 state  n={len(diff)}  P6 dev " +
              (f"{min(diff):.2f}-{max(diff):.2f}" if diff else "--"))
        if same and diff:
            print(f"    ratio of minima: {min(diff) / max(same):.2f}x "
                  f"(smallest cross-state move over largest same-state move)")
