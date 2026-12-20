"""Which field convention do our processed connections actually use?

Saif's gating question: does connected_atom_index, as the featurizer reads it, contain the
peptide bonds adjacent to modified residues? The featurizer reads connections BY NAME:
    connected_chain_index <- (chain_1, chain_2)
    connected_atom_index  <- (atom_1, atom_2)
so if the values sit in the opposite fields, those bonds are recorded and still not covered.
Validity test is src/step6_write.py reorder_connections.valid(), verbatim in spirit.
"""
import glob, os, sys
import numpy as np

def valid(rows, chains, residues, n_atoms):
    for c1, c2, r1, r2, a1, a2 in rows.tolist():
        for c, r, a in ((c1, r1, a1), (c2, r2, a2)):
            if c >= len(chains) or r >= len(residues) or a >= n_atoms:
                return False
            chain, res = chains[c], residues[r]
            if not 0 <= r - int(chain["res_idx"]) < int(chain["res_num"]):
                return False
            if not 0 <= a - int(res["atom_idx"]) < int(res["atom_num"]):
                return False
    return True

d = sys.argv[1]
tot = withconn = asnamed = asswapped = neither = both = 0
examples = {"named": [], "swapped": [], "neither": []}
for p in sorted(glob.glob(os.path.join(d, "*.npz"))):
    try:
        s = np.load(p, allow_pickle=False)
    except Exception:
        continue
    if "connections" not in s:
        continue
    tot += 1
    c = s["connections"]
    if len(c) == 0:
        continue
    withconn += 1
    ch, r, a = s["chains"], s["residues"], len(s["atoms"])
    named = np.stack([c[f] for f in ("chain_1","chain_2","res_1","res_2","atom_1","atom_2")], 1)
    sw = named.copy(); sw[:, [0,1,4,5]] = named[:, [4,5,0,1]]
    vn, vs = valid(named, ch, r, a), valid(sw, ch, r, a)
    rid = os.path.basename(p)[:-4]
    if vn and vs: both += 1
    elif vn:      asnamed += 1;   examples["named"].append(rid)
    elif vs:      asswapped += 1; examples["swapped"].append(rid)
    else:         neither += 1;   examples["neither"].append(rid)

print(f"processed structures scanned      : {tot}")
print(f"  with at least one connection    : {withconn}")
print(f"  valid AS STORED (chain_1=chain) : {asnamed}")
print(f"  valid ONLY IF SWAPPED           : {asswapped}   <-- featurizer would misread these")
print(f"  valid either way (ambiguous)    : {both}")
print(f"  valid neither way               : {neither}")
for k, v in examples.items():
    if v:
        print(f"  {k}: {len(v)} e.g. {v[:8]}")
