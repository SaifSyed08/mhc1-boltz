"""Peptide backbone vs peptide side chain: does the guidance move what we score?"""
import sys
import numpy as np
sys.path.insert(0, "boltz-src/src")
from boltz.data.types import Structure

B = "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216/structures"
P = "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_potsmoke2_20261216/structures"
BB = {"N", "CA", "C", "O"}
for rid in ("7cir", "7dyn"):
    st = Structure.load(f"data/processed/structures/{rid}.npz")
    a = np.load(f"{B}/{rid}/coords.npz")["pred"].astype(np.float64)
    b = np.load(f"{P}/{rid}/coords.npz")["pred"].astype(np.float64)
    d = np.linalg.norm(a - b, axis=2)
    pep = [c for c in st.chains if int(c["res_num"]) < 30][0]
    s, n = int(pep["atom_idx"]), int(pep["atom_num"])
    names = []
    for ri in range(int(pep["res_idx"]), int(pep["res_idx"]) + int(pep["res_num"])):
        r = st.residues[ri]
        for ai in range(int(r["atom_idx"]), int(r["atom_idx"]) + int(r["atom_num"])):
            # Atom names are 4 int8s, ASCII minus 32 (verified: 46 -> "N", [35,33] -> "CA").
            # An earlier decode via bytes() produced 0 CA atoms and the script still "ran".
            names.append("".join(chr(c + 32) for c in st.atoms[ai]["name"] if c != 0))
    assert len(names) == n, (len(names), n)
    assert sum(x == "CA" for x in names) == int(pep["res_num"]), "CA count != residue count"
    names = np.array(names)
    ca = np.flatnonzero(names == "CA") + s
    bb = np.flatnonzero(np.isin(names, list(BB))) + s
    sc = np.array([i for i in range(s, s + n) if i not in set(bb.tolist())])
    print(f"\n== {rid}  peptide {n} atoms: {len(ca)} CA, {len(bb)} backbone, {len(sc)} side chain")
    for lab, idx in (("CA only", ca), ("backbone N/CA/C/O", bb), ("side chain", sc)):
        sub = d[:, idx]
        print(f"   {lab:<20} mean |disp| {sub.mean():.4f} A   median {np.median(sub):.4f}   "
              f"max {sub.max():.4f}   frac >0.1 A {100*(sub > 0.1).mean():5.1f}%")
