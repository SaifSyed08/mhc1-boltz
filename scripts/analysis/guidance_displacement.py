"""Where did the guidance actually move atoms? Peptide vs the rest."""
import sys
import numpy as np
sys.path.insert(0, "boltz-src/src")
from boltz.data.types import Structure

B = "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216/structures"
P = "runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_potsmoke2_20261216/structures"
for rid in ("7cir", "7dyn"):
    st = Structure.load(f"data/processed/structures/{rid}.npz")
    a = np.load(f"{B}/{rid}/coords.npz")["pred"].astype(np.float64)
    b = np.load(f"{P}/{rid}/coords.npz")["pred"].astype(np.float64)
    d = np.linalg.norm(a - b, axis=2)                    # (N, natoms)
    print(f"\n== {rid}  chains:")
    for ch in st.chains:
        name = ch["name"] if isinstance(ch["name"], str) else str(ch["name"])
        s, n = int(ch["atom_idx"]), int(ch["atom_num"])
        if s + n > d.shape[1]:
            print(f"   {name}: atoms {s}:{s+n} outside dump width {d.shape[1]} -- skipped")
            continue
        sub = d[:, s:s + n]
        share = (sub ** 2).sum() / (d ** 2).sum()
        print(f"   chain {name:>3}  res {int(ch['res_num']):>3}  atoms {n:>5}  "
              f"mean |disp| {sub.mean():.4f} A  max {sub.max():.4f} A  "
              f"share of total squared displacement {100*share:5.1f}%")
