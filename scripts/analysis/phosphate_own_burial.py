#!/usr/bin/env python3
"""PREREG_phosphate_own_burial_selector.md. Locates modified residues dynamically
by name (SEP/TPO/PTR), never by hardcoded position. Target atom set is the
phosphate group's own atoms only {P,O1P,O2P,O3P} (or OP1/OP2/OP3 fallback,
checked and printed), excluded from the occluder set by construction via
pred_sasa.burial()'s own tgt/others_pep split -- no self-occlusion double count."""
import sys
sys.path.insert(0, "scripts")
import numpy as np
from pred_sasa import walk, kabsch, burial

PHOS_SETS = [{"P", "O1P", "O2P", "O3P"}, {"P", "OP1", "OP2", "OP3"}]
MOD_NAMES = {"SEP", "TPO", "PTR"}


def locate_modified(meta, pep_ci):
    """Return {0-indexed peptide position: resname} for every modified residue,
    located by chemistry, not position."""
    out = {}
    for m in meta:
        if m["chain"] == pep_ci and m["resname"] in MOD_NAMES:
            out[m["pos"]] = m["resname"]
    return out


def phosphate_atom_set(meta, pep_ci, pos):
    present = {m["name"] for m in meta if m["chain"] == pep_ci and m["pos"] == pos}
    for cand in PHOS_SETS:
        if cand <= present:
            return cand
    raise RuntimeError(f"no recognised phosphate atom set at pos {pos}; present={sorted(present)}")


def burial_series(rid, blocks_dirs, probe=1.4):
    order, meta, z = walk(rid)
    prot = {}
    for m in meta:
        if m["mol_type"] == 0:
            prot.setdefault(m["chain"], m["res_num"])
    pep_ci = min(prot, key=lambda c: prot[c])
    mods = locate_modified(meta, pep_ci)
    if not mods:
        print(f"  {rid}: NO modified residue found -- not a phospho-conditioned record")
        return None, None

    results = {pos: [] for pos in mods}
    for bdir in blocks_dirs:
        d = np.load(bdir, allow_pickle=True)
        if len(order) != len(d["true"]):
            sys.exit(f"ERROR: {bdir}: atom count mismatch {len(order)} vs {len(d['true'])}")
        res_mask = d["resolved"].astype(bool)
        npz_xyz = z["atoms"]["coords"][order].astype(float)
        R, t = kabsch(npz_xyz[res_mask], d["true"][res_mask].astype(float))
        resid = float(np.sqrt((np.linalg.norm(
            (npz_xyz[res_mask] @ R.T + t) - d["true"][res_mask].astype(float), axis=1) ** 2).mean()))
        det = float(np.linalg.det(R))
        if not (np.isfinite(resid) and np.isfinite(det)) or resid > 0.01 or det < 0:
            sys.exit(f"ERROR: {bdir}: atom-order check failed (resid {resid:.4f}, det {det:+.3f})")

        usable = lambda i: res_mask[i] and meta[i]["present"]
        pep_idx = [i for i in range(len(meta)) if meta[i]["chain"] == pep_ci and usable(i)]
        env_idx = [i for i in range(len(meta))
                   if meta[i]["chain"] != pep_ci and meta[i]["mol_type"] == 0 and usable(i)]

        for pos, resname in mods.items():
            atomset = phosphate_atom_set(meta, pep_ci, pos)
            tgt_idx = [i for i in range(len(meta))
                       if meta[i]["chain"] == pep_ci and meta[i]["pos"] == pos
                       and meta[i]["name"] in atomset and usable(i)]
            present = {meta[i]["name"] for i in tgt_idx}
            if atomset - present:
                sys.exit(f"ERROR: {bdir} pos {pos}: missing {sorted(atomset - present)}")
            bt, _, _ = burial(d["true"].astype(float), meta, tgt_idx, pep_idx, env_idx, probe)
            vals = [burial(d["pred"][s].astype(float), meta, tgt_idx, pep_idx, env_idx, probe)[0]
                    for s in range(d["pred"].shape[0])]
            results[pos].append((bt, vals, len(tgt_idx), resname))
    return mods, results


def report(rid, blocks_dirs):
    print(f"\n=== {rid} ===")
    mods, results = burial_series(rid, blocks_dirs)
    if mods is None:
        return {}
    out = {}
    for pos, blocklist in results.items():
        resname = blocklist[0][3]
        n_atoms = blocklist[0][2]
        truths = [b[0] for b in blocklist]
        vals = np.concatenate([b[1] for b in blocklist])
        print(f"  position {pos} ({resname}, n_atoms={n_atoms}): truth burial per block = "
              f"{[round(t,4) for t in truths]}")
        print(f"    predicted: n={len(vals)} mean={vals.mean():.4f} "
              f"range=[{vals.min():.4f},{vals.max():.4f}]")
        out[pos] = vals
    return out
