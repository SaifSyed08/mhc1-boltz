"""The user's claim may be about the INTRA-peptide SEP4-Arg5 salt bridge (named in
RESULT_the_basin_is_reachable_the_failure_is_selection.md's own 'what this licenses
next' section), not an inter-chain phosphate-to-heavy-chain-Arg62 contact. Check that,
in the exact 0.824 A sample, independently."""
import sys
import numpy as np
sys.path.insert(0, "boltz-src/src")
from boltz.data.types import Structure

def decode(a):
    return "".join(chr(c + 32) for c in a if c != 0)

st = Structure.load("data/processed/structures/7cir.npz")
pep = [c for c in st.chains if int(c["res_num"]) < 30][0]

rows = []
for local_k, ri in enumerate(range(int(pep["res_idx"]), int(pep["res_idx"]) + int(pep["res_num"]))):
    r = st.residues[ri]
    atoms = {}
    for ai in range(int(r["atom_idx"]), int(r["atom_idx"]) + int(r["atom_num"])):
        atoms[decode(st.atoms[ai]["name"])] = ai
    rows.append((local_k + 1, atoms))  # 1-indexed position

for pos, atoms in rows:
    tag = "SEP" if "P" in atoms else ("ARG" if "NH1" in atoms else "")
    if tag:
        print(f"  position {pos}: {tag}  atoms={list(atoms.keys())}")

sep_atoms = rows[3][1]   # position 4
arg5_atoms = rows[4][1]  # position 5
print(f"\nSEP4 phosphate atoms: {[(k, v) for k, v in sep_atoms.items() if k in ('P','O1P','O2P','O3P')]}")
print(f"Arg5 guanidinium atoms: {[(k, v) for k, v in arg5_atoms.items() if k in ('CZ','NH1','NH2','NE')]}")

arm = "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261218/structures/7cir/coords.npz"
pred = np.load(arm)["pred"].astype(np.float64)[1]  # sample idx 1, the 0.824 A sample

print(f"\nSEP4-phosphate <-> Arg5-guanidinium distances in the 0.824 A sample:")
for pname, pidx in sep_atoms.items():
    if pname not in ("P", "O1P", "O2P", "O3P"):
        continue
    for aname, aidx in arg5_atoms.items():
        if aname not in ("CZ", "NH1", "NH2", "NE"):
            continue
        d = float(np.linalg.norm(pred[pidx] - pred[aidx]))
        print(f"  {pname} -- {aname}: {d:.3f} A")

# also compute the same in the crystal truth, for reference
truth = np.array([a["coords"] for a in st.atoms], dtype=np.float64)
print(f"\nSame distances in 7CIR's own crystal:")
for pname, pidx in sep_atoms.items():
    if pname not in ("P", "O1P", "O2P", "O3P"):
        continue
    for aname, aidx in arg5_atoms.items():
        if aname not in ("CZ", "NH1", "NH2", "NE"):
            continue
        d = float(np.linalg.norm(truth[pidx] - truth[aidx]))
        print(f"  {pname} -- {aname}: {d:.3f} A")
