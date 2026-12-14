#!/usr/bin/env python3
"""How much do intra-residue 1-2 and 1-3 heavy-atom distances actually vary in real structures?
Sets a defensible flat-bottom tolerance for the residue projection. Crystals are used ONLY to
check that a band of a given width does not clip valid geometry -- never as a target."""
import glob, sys
from collections import defaultdict
import numpy as np, gemmi

per = defaultdict(list)
nres = 0
for p in sorted(glob.glob("/Users/saifsyed08/work/structures/*.cif")):
    st = gemmi.read_structure(p); st.remove_alternative_conformations(); st.remove_hydrogens()
    for ch in st[0]:
        if len(ch) > 30:            # peptides and short chains only, as the projection does
            continue
        for res in ch:
            at = [(a.name, np.array([a.pos.x, a.pos.y, a.pos.z])) for a in res if a.element.name != "H"]
            if len(at) < 3:
                continue
            nres += 1
            X = np.array([a[1] for a in at]); nm = [a[0] for a in at]
            D = np.linalg.norm(X[:, None] - X[None], axis=-1)
            A = (D <= 1.95) & (D > 0.1)
            three = ((A.astype(int) @ A.astype(int)) > 0) & ~A & (D > 0.1)
            for M, tag in ((A, "12"), (three, "13")):
                ii, jj = np.where(np.triu(M, 1))
                for i, j in zip(ii, jj):
                    key = (tag, res.name, tuple(sorted((nm[i], nm[j]))))
                    per[key].append(D[i, j])

print(f"{nres} residues in chains of <= 30 residues, {len(per)} distinct (class, restype, pair) keys")
for tag in ("12", "13"):
    dev = []
    for k, v in per.items():
        if k[0] != tag or len(v) < 2:
            continue
        v = np.array(v); dev.extend(np.abs(v - np.median(v)))
    dev = np.array(dev)
    print(f"  {tag}: n={len(dev)} deviation from the per-key median: med {np.median(dev):.3f} "
          f"p95 {np.percentile(dev,95):.3f} p99 {np.percentile(dev,99):.3f} max {dev.max():.3f}")
# the widest single keys, to see whether a flat tolerance is even the right shape
rows = sorted(((np.ptp(v), k, len(v)) for k, v in per.items() if len(v) >= 3), reverse=True)[:6]
for sp, k, n in rows:
    print(f"    widest: {k[0]} {k[1]:<4} {k[2]} n={n} range {sp:.3f}")
