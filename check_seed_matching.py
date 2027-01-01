import sys
sys.path.insert(0, 'scripts/analysis')
sys.path.insert(0, 'scripts')
import numpy as np
import score_phosbench as SP
import openmm_interface_score as M

BASE_ARM = 'runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214'
ra = SP.Rec('7cir', BASE_ARM)
d, res, ch, at, elem_src, atom_res, atom_chain, rn = M.build_metadata('7cir')
n = ra.n_kept
elem_dump = np.full(n, -1, dtype=np.int64)
resname_dump = [None]*n
reschain_dump = np.full(n, -1, dtype=np.int64)
resnum_dump = np.full(n, -1, dtype=np.int64)
for si, di in enumerate(ra.remap):
    if di >= 0:
        elem_dump[di] = elem_src[si]
        resname_dump[di] = rn[atom_res[si]]
        reschain_dump[di] = atom_chain[si]
        resnum_dump[di] = atom_res[si]
an_dump = [None]*n
for si, di in enumerate(ra.remap):
    if di >= 0:
        an_dump[di] = ra.an[si]
name_to_atomidx = {(int(resnum_dump[i]), an_dump[i]): i for i in range(n)}
last_r_per_chain = {}
for i in range(n):
    c = int(reschain_dump[i])
    last_r_per_chain[c] = max(last_r_per_chain.get(c, -1), int(resnum_dump[i]))
sep_residues_native = sorted(set(r for i,r in enumerate(resnum_dump) if resname_dump[i]=='SEP'))
print('native sep_residues:', sep_residues_native)

import openmm.app as app
top, coords_nm = M.build_positions_and_topology(
    ra, '7cir', 'true', app, elem_dump, resname_dump, reschain_dump, resnum_dump,
    an_dump, name_to_atomidx, last_r_per_chain, sep_residues_native)

full_resnum, full_reschain = M.full_topology_resnum_reschain(top, resnum_dump, reschain_dump)

# fake res_map: just atom-name dict per (chain,resnum), built straight from the
# pre-addHydrogens topology (no need for the real post-addHydrogens one for
# this RNG-stream diagnostic -- resample_one_residue/resample_phosphate only
# care about atom names present).
res_map = {}
for a in top.atoms():
    key = (int(full_reschain[a.index]), int(full_resnum[a.index]))
    res_map.setdefault(key, {})[a.name] = a.index

print('res_map iteration order, first 5 and around resnum 379:')
keys = list(res_map.keys())
print(' first 5:', keys[:5])
idx379 = [i for i,k in enumerate(keys) if k[1] == 379]
print(' position of resnum 379 in iteration order:', idx379, 'of', len(keys), 'total residues')
print(' keys around there:', keys[max(0,idx379[0]-2):idx379[0]+5])

# scenario 1: sep_residues = [379] (like native/D)
rng1 = np.random.default_rng(7)
out1 = M.resample_all_sidechains(coords_nm, res_map, [379], rng1)

# scenario 2: sep_residues = [] (like dephospho/C, same seed)
rng2 = np.random.default_rng(7)
out2 = M.resample_all_sidechains(coords_nm, res_map, [], rng2)

# compare per-residue: do residues BEFORE 379 match exactly? after?
diffs = np.linalg.norm(out1 - out2, axis=1)
for k, atoms in res_map.items():
    idxs = list(atoms.values())
    d = diffs[idxs].max()
    if d > 1e-9:
        print(f'  DIVERGES at resnum {k[1]} (chain {k[0]}): max atom diff {d:.6f} nm')
        break
else:
    print('  no divergence found at all (unexpected)')

# summarize: how many residues total diverge
diverging_residues = []
for k, atoms in res_map.items():
    idxs = list(atoms.values())
    if diffs[idxs].max() > 1e-9:
        diverging_residues.append(k)
print(f'{len(diverging_residues)} of {len(res_map)} residues diverge between sep_residues=[379] and sep_residues=[] (same seed=7)')
print('first few diverging:', diverging_residues[:10])
