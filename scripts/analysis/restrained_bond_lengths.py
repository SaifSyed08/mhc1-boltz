"""Are the broken peptide bonds too SHORT or too LONG?

ConnectionsPotential is a FlatBottomPotential with lower_bounds = None, i.e. -inf
(potentials.py:209). It penalises only distances ABOVE its 2.0 A buffer. The covalent gate
accepts C(i)-N(i+1) in 1.20-1.45 A. So a bond at 1.7 A is a violation the potential does not
touch, and a bond at 0.97 A -- the failure this project documented -- is one it CANNOT touch,
because it has no repulsive branch at all.
"""
import sys
import numpy as np
sys.path.insert(0, "boltz-src/src")
from boltz.data.types import Structure
from boltz.data.feature.featurizer import _normalise_connections

GATE_LO, GATE_HI, BUFFER = 1.20, 1.45, 2.0

for rid, arm in (("7cir", sys.argv[1]), ("7dyn", sys.argv[1])):
    st = Structure.load(f"data/processed/structures/{rid}.npz")
    conn = _normalise_connections(st, context=rid + ": ")
    if len(conn) == 0:
        print(f"{rid}: no connections"); continue
    z = np.load(f"runs/eval_val99/{arm}/structures/{rid}/coords.npz")
    pred = z["pred"].astype(np.float64)          # (N, natoms, 3)
    truth = z["true"].astype(np.float64)
    pairs = [(int(c["atom_1"]), int(c["atom_2"])) for c in conn]
    print(f"\n== {rid}  {pred.shape[0]} samples, {len(pairs)} restrained bonds "
          f"(arm {arm.split('_keyed_')[-1]})")
    for bi, (a1, a2) in enumerate(pairs):
        d = np.linalg.norm(pred[:, a1] - pred[:, a2], axis=1)
        dt = float(np.linalg.norm(truth[a1] - truth[a2]))
        too_short = int((d < GATE_LO).sum())
        too_long_gate = int((d > GATE_HI).sum())
        above_buf = int((d > BUFFER).sum())
        print(f"   bond {bi}: crystal {dt:.3f} A | pred mean {d.mean():.3f} "
              f"min {d.min():.3f} max {d.max():.3f}")
        print(f"            < {GATE_LO} A (gate fails, potential CANNOT act): {too_short}/{len(d)}")
        print(f"            > {GATE_HI} A (gate fails):                      {too_long_gate}/{len(d)}")
        print(f"            > {BUFFER} A (potential DOES act):               {above_buf}/{len(d)}")
