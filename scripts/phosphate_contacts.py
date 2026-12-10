#!/usr/bin/env python3
"""Does the crystal's buried P6 phosphate make contacts the prediction does not?

This is the untested half of Ernest's topic-3 question 4. `RESULT_reranker_ceiling.md`
already bounds what a rescorer can BUY (0.110 A median over existing samples,
~0 for the phospho family, because the right conformer is never sampled). It
says nothing about whether physics can RECOGNISE the right conformer once it is
in front of it. That is a different and more basic question, and if the answer
is no then DeepRank-as-rescorer is dead for a second, independent reason.

The measurement is deliberately not an energy function. A hand-rolled energy
would invite an argument about the force field that this project cannot win.
Instead it counts a specific, interpretable interaction: contacts between the
phosphate oxygens of a modified residue and the basic nitrogens of the groove
(ARG NE/NH1/NH2, LYS NZ, HIS ND1/NE2). A phosphate buried in a groove lined
with arginines is making salt bridges; one swung into solvent is not. The count
is a fact about coordinates, not a model of energy.

Three things are reported per structure, for the truth and for each sample:
  * n_salt   -- phosphate O within SALT_CUT of a basic N
  * d_min    -- closest such distance
  * n_clash  -- any heavy-atom pair under CLASH_CUT, as a sanity check that a
                "better" pose is not simply interpenetrating the protein

Truth coordinates come from the SAME dump as the predictions and go through the
SAME code, so a difference cannot be an artifact of two readers disagreeing --
that failure has already cost this project one retraction.
"""
import argparse
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from pred_sasa import REPO, walk, kabsch  # noqa: E402

SALT_CUT = 4.0      # A, generous for a salt bridge / H-bond to a phosphate
CLASH_CUT = 2.2     # A, heavy-atom interpenetration

# Phosphate (and phosphonate / sulfate) oxygens on the modified residues this
# project sees. OSE is a sulfate, E7P a phosphonate; both carry the same
# negative-oxygen chemistry the basic groove residues would coordinate.
ACID_O = {"O1P", "O2P", "O3P", "OP1", "OP2", "OP3", "O1S", "O2S", "O3S"}
BASIC_N = {("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
           ("LYS", "NZ"),
           ("HIS", "ND1"), ("HIS", "NE2")}


def contacts(xyz, meta, acid_idx, basic_idx):
    if not acid_idx or not basic_idx:
        return 0, float("nan")
    a = xyz[acid_idx]
    b = xyz[basic_idx]
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1)
    return int((d < SALT_CUT).sum()), float(d.min())


def clashes(xyz, meta, pep_idx, env_idx):
    if not pep_idx or not env_idx:
        return 0
    d = np.linalg.norm(xyz[pep_idx][:, None, :] - xyz[env_idx][None, :, :], axis=-1)
    return int((d < CLASH_CUT).sum())


def analyse(rid, ckpt_dir):
    dump = ckpt_dir / "structures" / rid / "coords.npz"
    if not dump.exists():
        return None
    d = np.load(dump, allow_pickle=True)
    order, meta, z = walk(rid)
    if len(order) != len(d["true"]):
        sys.exit(f"ERROR: {rid}/{ckpt_dir.name}: reconstructed {len(order)} atoms, "
                 f"dump has {len(d['true'])}. Refusing to guess.")

    # Same verification as pred_sasa.py: prove the atom order before using it.
    res_mask = d["resolved"].astype(bool)
    npz_xyz = z["atoms"]["coords"][order].astype(float)
    R, t = kabsch(npz_xyz[res_mask], d["true"][res_mask].astype(float))
    resid = float(np.sqrt((np.linalg.norm(
        (npz_xyz[res_mask] @ R.T + t) - d["true"][res_mask].astype(float),
        axis=1) ** 2).mean()))
    det = float(np.linalg.det(R))
    if not (np.isfinite(resid) and np.isfinite(det)) or resid > 0.01 or det < 0:
        sys.exit(f"ERROR: {rid}/{ckpt_dir.name}: atom-order reconstruction failed "
                 f"(residual {resid:.4f} A, det {det:+.3f}).")

    prot = {}
    for m in meta:
        if m["mol_type"] == 0:
            prot.setdefault(m["chain"], m["res_num"])
    pep_ci = min(prot, key=lambda c: prot[c])
    usable = lambda i: res_mask[i] and meta[i]["present"]

    pep_idx = [i for i in range(len(meta)) if meta[i]["chain"] == pep_ci and usable(i)]
    env_idx = [i for i in range(len(meta)) if meta[i]["chain"] != pep_ci and usable(i)]
    acid_idx = [i for i in pep_idx if meta[i]["name"] in ACID_O]
    basic_idx = [i for i in env_idx
                 if (meta[i]["resname"], meta[i]["name"]) in BASIC_N]

    if not acid_idx:
        return {"rid": rid, "skip": "no phosphate/sulfate oxygens on the peptide"}

    rows = []
    for label, xyz in [("truth", d["true"].astype(float))] + \
                      [(f"sample{j}", s.astype(float)) for j, s in enumerate(d["pred"])]:
        n, dmin = contacts(xyz, meta, acid_idx, basic_idx)
        rows.append((label, n, dmin, clashes(xyz, meta, pep_idx, env_idx)))
    return {"rid": rid, "n_acid": len(acid_idx), "n_basic": len(basic_idx), "rows": rows}


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pull-root", default=str(pathlib.Path.home() / "work" / "ls6-pull"))
    ap.add_argument("--subdir", default="eval_val99")
    ap.add_argument("--ckpt", action="append")
    ap.add_argument("--records", default="7cir,7dyn,7cis")
    args = ap.parse_args()

    root = pathlib.Path(args.pull_root).expanduser() / args.subdir
    ckpts = args.ckpt or ["conf_pre", "conf_abrupt1"]
    print(f"salt-bridge cut {SALT_CUT} A, clash cut {CLASH_CUT} A")
    print("acid O: phosphate/phosphonate/sulfate oxygens on the peptide")
    print("basic N: ARG NE/NH1/NH2, LYS NZ, HIS ND1/NE2 on MHC + b2m\n")

    for ck in ckpts:
        cdir = root / ck
        print(f"===== {ck} =====")
        for rid in [r.strip().lower() for r in args.records.split(",") if r.strip()]:
            out = analyse(rid, cdir)
            if out is None:
                print(f"  {rid}: no dump in {ck}")
                continue
            if "skip" in out:
                print(f"  {rid}: {out['skip']}")
                continue
            print(f"  {rid}  ({out['n_acid']} acid O, {out['n_basic']} basic N in range)")
            print(f"    {'pose':<10} {'n_salt':>7} {'d_min':>8} {'n_clash':>8}")
            for label, n, dmin, ncl in out["rows"]:
                star = "  <- crystal" if label == "truth" else ""
                print(f"    {label:<10} {n:>7} {dmin:>8.2f} {ncl:>8}{star}")
            print()


if __name__ == "__main__":
    main()
