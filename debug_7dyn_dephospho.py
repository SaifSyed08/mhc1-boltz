import sys
sys.path.insert(0, 'scripts/analysis')
sys.path.insert(0, 'scripts')
import numpy as np
import score_phosbench as SP
import openmm_interface_score as M
import openmm.app as app

BASE_ARM = 'runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214'
ra = SP.Rec('7dyn', BASE_ARM)
d, res, ch, at, elem_src, atom_res, atom_chain, rn = M.build_metadata('7dyn')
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
sep_residues = sorted(set(r for i,r in enumerate(resnum_dump) if resname_dump[i]=='SEP'))
print('sep_residues:', sep_residues)

top, coords_nm = M.build_positions_and_topology(
    ra, '7dyn', 0, app, elem_dump, resname_dump, reschain_dump, resnum_dump,
    an_dump, name_to_atomidx, last_r_per_chain, sep_residues)

full_resnum, full_reschain = M.full_topology_resnum_reschain(top, resnum_dump, reschain_dump)
drop_idx = [a.index for a in top.atoms() if full_resnum[a.index]==379 and a.name in ('P','O1P','O2P','O3P')]
print('drop_idx len:', len(drop_idx))
target_res_index = next(r.index for r in top.residues() if any(a.index==drop_idx[0] for a in r.atoms()))
new_top, new_coords, new_to_old = M.dephosphorylate_by_index(top, coords_nm, drop_idx, {target_res_index: 'SER'})

new_resnum = np.array([full_resnum[o] for o in new_to_old])
for r in new_top.residues():
    idxs = [a.index for a in r.atoms()]
    if any(new_resnum[i]==381 for i in idxs):
        print('residue 381 name:', r.name, 'atoms:', [a.name for a in r.atoms()])
        bonds_381 = [(b.atom1.name, b.atom2.name) for b in new_top.bonds()
                     if b.atom1.index in idxs or b.atom2.index in idxs]
        print('bonds touching 381:', bonds_381)
