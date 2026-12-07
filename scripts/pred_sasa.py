"""Does the MODEL place P6 buried or exposed?

`pser_sasa.py` answers this for the deposited crystals. It says nothing about a
prediction, and on 2026-12-07 a claim that "the model places Ser6 exposed" had to
be withdrawn for exactly that reason: accessibility had only ever been computed
on crystals, and the claim was an inference from a backbone deviation. The
predicted coordinates were on disk the whole time. This measures them.

Method is identical to `pser_sasa.py` -- burial = 1 - SASA(residue, in complex) /
SASA(residue, peptide alone), Lee-Richards, probe 1.4 A, shared SER/SEP atom set
(N, CA, C, O, CB, OG) -- so the numbers are directly comparable to the crystal
table in reports/RESULT_sasa.md.

Coordinates come from the dumps written by `src/structure_dump.py`, which store a
flat (n_atoms, 3) array with no atom names. Identity is reconstructed by walking
the tokenizer's order over `data/processed/structures/<rid>.npz`, the same walk
`which_conformer.py` uses. The walk is verified, not assumed: the reconstructed
atom count must equal the dump's, and superposing the npz coordinates onto the
dump's own `true` array must leave a residual under 0.01 A with a proper
rotation. The batch applies a random rigid augmentation, so the RAW per-atom
deviation is large by design and means nothing; the residual after superposition
is the real check.

TWO CONTROLS ARE BUILT IN AND BOTH ARE PRINTED.

  1. The dump's own `true` coordinates are scored alongside the predictions. That
     number should reproduce the crystal figure from pser_sasa.py. If it does
     not, the pipeline is wrong and no prediction number means anything.
  2. The atom set is the dump's `resolved` mask intersected with the shared
     SER/SEP names, identical for truth and prediction, so a burial difference
     cannot come from scoring different atoms.

A checkpoint is named by its DIRECTORY, never inferred. Flattening several dump
directories into one folder is what silently dropped checkpoint attribution and
caused the section 8 misattribution; the layout here keeps one directory per
checkpoint and the directory name is reported with every number.

Usage:
    python scripts/pred_sasa.py
    python scripts/pred_sasa.py --position 4
    python scripts/pred_sasa.py --pull-root ~/work/ls6-pull --ckpt conf_pre
"""
import argparse
import pathlib
import sys

import freesasa
import gemmi
import numpy as np

REPO = pathlib.Path(__file__).resolve().parent.parent

RADII = {6: 1.70, 7: 1.55, 8: 1.52, 15: 1.80, 16: 1.80, 34: 1.90}
SHARED_SER_SEP = {"N", "CA", "C", "O", "CB", "OG"}


def atom_name(raw):
    return "".join(chr(c + 32) for c in raw if c > 0).strip()


def walk(rid):
    """Tokenizer atom order plus per-atom metadata, from the processed npz."""
    path = REPO / "data/processed/structures" / f"{rid}.npz"
    if not path.exists():
        sys.exit(f"ERROR: {path} missing. Pull it from LS6 "
                 f"(data/processed/structures/{rid}.npz).")
    z = np.load(path, allow_pickle=True)
    atoms, residues, chains, mask = z["atoms"], z["residues"], z["chains"], z["mask"]
    order, meta = [], []
    for ci, ch in enumerate(chains):
        if not mask[ci]:
            continue
        r0, rn = int(ch["res_idx"]), int(ch["res_num"])
        for rpos, res in enumerate(residues[r0:r0 + rn]):
            a0, an = int(res["atom_idx"]), int(res["atom_num"])
            for k in range(a0, a0 + an):
                order.append(k)
                meta.append({"chain": ci, "pos": rpos,
                             "name": atom_name(atoms[k]["name"]),
                             "resname": str(res["name"]),
                             "element": int(atoms[k]["element"]),
                             "mol_type": int(ch["mol_type"]),
                             "res_num": rn,
                             "present": bool(res["is_present"])
                                        and bool(atoms[k]["is_present"])})
    return np.array(order), meta, z


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def sasa(coords, elements, probe):
    flat, radii = [], []
    for (x, y, z), el in zip(coords, elements):
        if el not in RADII:
            sys.exit(f"ERROR: no radius for element Z={el}. Add it to RADII.")
        flat.extend((float(x), float(y), float(z)))
        radii.append(RADII[el])
    params = freesasa.Parameters({"probe-radius": probe,
                                  "algorithm": freesasa.LeeRichards,
                                  "n-slices": 100})
    r = freesasa.calcCoord(flat, radii, params)
    return [r.atomArea(i) for i in range(r.nAtoms())]


def burial(xyz, meta, target_idx, pep_idx, env_idx, probe):
    """Burial of target atoms, occluded by env, referenced to the peptide alone."""
    tgt = list(target_idx)
    others_pep = [i for i in pep_idx if i not in set(tgt)]
    n = len(tgt)
    el = lambda idx: [meta[i]["element"] for i in idx]
    alone = sasa(xyz[tgt + others_pep], el(tgt + others_pep), probe)[:n]
    whole = tgt + others_pep + list(env_idx)
    comp = sasa(xyz[whole], el(whole), probe)[:n]
    a, c = sum(alone), sum(comp)
    if a <= 0:
        return None, a, c
    return 1.0 - c / a, a, c


def analyse(rid, ckpt_dir, position, probe):
    dump = ckpt_dir / "structures" / rid / "coords.npz"
    if not dump.exists():
        return None
    d = np.load(dump, allow_pickle=True)
    order, meta, z = walk(rid)

    if len(order) != len(d["true"]):
        sys.exit(f"ERROR: {rid} in {ckpt_dir.name}: reconstructed {len(order)} "
                 f"atoms, dump has {len(d['true'])}. Refusing to guess.")

    # Verify the atom ordering rather than trusting it.
    res_mask = d["resolved"].astype(bool)
    npz_xyz = z["atoms"]["coords"][order].astype(float)
    R, t = kabsch(npz_xyz[res_mask], d["true"][res_mask].astype(float))
    resid = float(np.sqrt((np.linalg.norm(
        (npz_xyz[res_mask] @ R.T + t) - d["true"][res_mask].astype(float),
        axis=1) ** 2).mean()))
    # NOT `if resid > 0.01`: a nan residual makes that comparison False and the
    # guard passes silently, which is the failure mode this check exists to
    # prevent. Require a finite, small residual and a proper rotation explicitly.
    det = float(np.linalg.det(R))
    if not (np.isfinite(resid) and np.isfinite(det)) or resid > 0.01 or det < 0:
        sys.exit(f"ERROR: {rid} in {ckpt_dir.name}: atom-order reconstruction "
                 f"failed (residual {resid:.4f} A, det {det:+.3f}).")

    prot = {}
    for m in meta:
        if m["mol_type"] == 0:
            prot.setdefault(m["chain"], m["res_num"])
    pep_ci = min(prot, key=lambda c: prot[c])

    usable = lambda i: res_mask[i] and meta[i]["present"]
    pep_idx = [i for i in range(len(meta))
               if meta[i]["chain"] == pep_ci and usable(i)]
    env_idx = [i for i in range(len(meta))
               if meta[i]["chain"] != pep_ci and meta[i]["mol_type"] == 0
               and usable(i)]
    tgt_idx = [i for i in range(len(meta))
               if meta[i]["chain"] == pep_ci and meta[i]["pos"] == position - 1
               and meta[i]["name"] in SHARED_SER_SEP and usable(i)]

    resname = next((meta[i]["resname"] for i in range(len(meta))
                    if meta[i]["chain"] == pep_ci and meta[i]["pos"] == position - 1),
                   "???")
    present = {meta[i]["name"] for i in tgt_idx}
    if SHARED_SER_SEP - present:
        return {"rid": rid, "ckpt": ckpt_dir.name, "resname": resname,
                "skip": f"missing shared atoms {sorted(SHARED_SER_SEP - present)}"}

    out = {"rid": rid, "ckpt": ckpt_dir.name, "resname": resname,
           "n_atoms": len(tgt_idx), "resid": resid, "samples": []}
    b, _, _ = burial(d["true"].astype(float), meta, tgt_idx, pep_idx, env_idx, probe)
    out["truth"] = b
    for s in range(d["pred"].shape[0]):
        b, _, _ = burial(d["pred"][s].astype(float), meta, tgt_idx, pep_idx,
                         env_idx, probe)
        out["samples"].append(b)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pull-root", default=str(pathlib.Path.home()/"work"/"ls6-pull"))
    ap.add_argument("--subdir", default="eval_val99")
    ap.add_argument("--ckpt", action="append",
                    help="checkpoint directory name; repeatable. "
                         "Default: conf_pre and conf_abrupt1")
    ap.add_argument("--records", default="7ciq,7cir,7dyn,7cis")
    ap.add_argument("--position", type=int, default=6)
    ap.add_argument("--probe", type=float, default=1.4)
    args = ap.parse_args()

    root = pathlib.Path(args.pull_root).expanduser() / args.subdir
    ckpts = args.ckpt or ["conf_pre", "conf_abrupt1"]
    records = args.records.split(",")

    print(f"P{args.position}, probe {args.probe} A, shared SER/SEP atoms, "
          f"Lee-Richards. Burial 1.0 = occluded, 0.0 = as exposed as the "
          f"peptide alone.\n")
    print(f"{'ckpt':14s} {'record':7s} {'res':5s} {'n':>2s} "
          f"{'truth':>7s} {'pred s0':>8s} {'pred s1':>8s} {'pred s2':>8s} "
          f"{'mean':>7s} {'order':>7s}")
    for ck in ckpts:
        cdir = root / ck
        if not cdir.exists():
            print(f"{ck}: missing at {cdir}")
            continue
        for rid in records:
            r = analyse(rid, cdir, args.position, args.probe)
            if r is None:
                print(f"{ck:14s} {rid:7s} no dump")
                continue
            if "skip" in r:
                print(f"{ck:14s} {rid:7s} {r['resname']:5s} -- {r['skip']}")
                continue
            s = r["samples"] + [None] * (3 - len(r["samples"]))
            cells = "".join(f"{v:8.3f}" if v is not None else f"{'-':>8s}"
                            for v in s[:3])
            print(f"{ck:14s} {rid:7s} {r['resname']:5s} {r['n_atoms']:2d} "
                  f"{r['truth']:7.3f}{cells} "
                  f"{np.mean(r['samples']):7.3f} {r['resid']:7.4f}")
    print("\n'truth' is the dump's own truth array, scored through this exact "
          "pipeline.\nIt must reproduce reports/RESULT_sasa.md or nothing above "
          "is meaningful.\n'order' is the atom-order residual after "
          "superposition; must be ~0.")


if __name__ == "__main__":
    main()
