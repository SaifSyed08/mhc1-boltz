#!/usr/bin/env python3
"""Apply parent-residue typing to PREPROCESSED structures, for the accuracy arm.

WHY THIS EXISTS, and why the obvious thing does not work
--------------------------------------------------------
`patches/parent_typing.py` patches `boltz/data/parse/schema.py`, which runs on
the `boltz predict` path. The training and evaluation path never calls it:
`boltz/data/module/training.py:131` does

    structure = np.load(target_dir / "structures" / f"{record.id}.npz")

and `boltz/data/module/` does not import `parse.schema` at all. So setting
`BOLTZ_PARENT_TYPING=treatment` on an eval job runs cleanly, changes nothing,
and produces numbers identical to the off arm -- a false negative that looks
like a real result. The chemistry arms (`runs/chem_typing_*`, via `boltz
predict`) are unaffected; only the accuracy arm needs this script.

WHAT IT CHANGES, and why that is the minimum
--------------------------------------------
Per phosphorylated residue, three fields of the `residues` array:

  res_type     -> the parent residue's token (treatment) or TRP (sham)
  is_standard  -> True
  atom_center  -> the CA atom;  atom_disto -> the CB atom

`is_standard` is NOT optional. `tokenize/boltz.py` branches on it, and the
non-standard branch HARD-CODES `res_type=unk_id` -- it never reads the
residue's own `res_type`. Changing `res_type` alone is therefore a no-op on
this path. Setting `is_standard=True` moves the residue onto the standard
branch, which does read `res_type`, `atom_center`, `atom_disto` and
`atom_num`, giving one residue-level token carrying the parent's identity with
all of the phosphate atoms retained.

Atom coordinates, the atom array, bonds, connections and atom ordering are
left EXACTLY as they are. No index is rewritten, so the aliasing bug that the
predict-path patch had to fix cannot occur here. `atom_center` and
`atom_disto` are resolved by atom NAME, not by position.

TWO THINGS TO KNOW BEFORE READING RESULTS
-----------------------------------------
1. There is no OXT in the preprocessed data. A deposited SEP carries exactly
   `N CA CB OG C O P O1P O2P O3P`. The spurious terminal oxygen is introduced
   at parse time from the CCD monomer template and is absent here. So this arm
   isolates the NAMING channel alone; it says nothing about the leaving-atom
   defect, which is a separate finding.

2. The stored atom order for SEP is `N CA CB OG C O ...`, whereas
   `const.ref_atoms["SER"]` is `N CA C O CB OG`. The featurizer builds a
   protein frame by position, `ref_atoms[res_type].index("C") == 2`, so a
   typed residue yields the frame (N, CA, CB) rather than (N, CA, C).
   That is wrong, and it is inert HERE for a checkable reason: frames are
   consumed only by `model/loss/confidence.py`, and the eval config sets
   `confidence_prediction: false`. If you turn confidence on, this script is
   no longer safe -- reorder the residue's atoms first, with a full index
   remap of bonds, coords, atom_center and atom_disto.

Unmodified records are hard-linked WHERE THE FILESYSTEM ALLOWS IT, and copied
otherwise -- on LS6's Lustre work filesystem `Path.hardlink_to` fails and every
one of them is a copy, so a typed dataset costs a full ~104 MB and the
filesystem does NOT protect the untouched records from drifting. The script
reports which of the two actually happened, counted from `st_nlink` rather than
from the branch it took, because the first version claimed 1,066 hard links
where there were none and a report repeated the number.

Usage:
  python3 scripts/retype_processed.py --src data/processed \
      --dst data/processed_typed_treatment --mode treatment
"""
from __future__ import annotations

import argparse
import pathlib
import shutil
import sys

import numpy as np

PHOSPHO_PARENT = {"SEP": "SER", "TPO": "THR", "PTR": "TYR"}
SHAM_TARGET = "TRP"


def atom_name(raw) -> str:
    """Decode Boltz's int8 atom-name encoding (ASCII minus 32)."""
    return "".join(chr(c + 32) for c in raw if c > 0)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=pathlib.Path, required=True)
    ap.add_argument("--dst", type=pathlib.Path, required=True)
    ap.add_argument("--mode", choices=("treatment", "sham"), required=True,
                    help="treatment: type each phospho residue as its parent. "
                         "sham: type it as TRP. Both keep every atom, so the "
                         "two arms differ only in the residue's identity.")
    ap.add_argument("--boltz-src", type=pathlib.Path,
                    default=pathlib.Path("boltz-src/src"),
                    help="path containing the boltz package, for const")
    a = ap.parse_args()

    sys.path.insert(0, str(a.boltz_src.resolve()))
    from boltz.data import const  # noqa: E402

    src_struct = a.src / "structures"
    dst_struct = a.dst / "structures"
    if not src_struct.is_dir():
        print(f"!! no structures under {src_struct}")
        return 1
    dst_struct.mkdir(parents=True, exist_ok=True)

    # Everything beside structures/ (manifest, id lists) is copied verbatim.
    for p in sorted(a.src.iterdir()):
        if p.name == "structures":
            continue
        tgt = a.dst / p.name
        if p.is_file() and not tgt.exists():
            shutil.copy2(p, tgt)

    n_linked = n_copied = n_typed = n_res = 0
    changed_records: list[str] = []
    problems: list[str] = []

    for f in sorted(src_struct.glob("*.npz")):
        d = np.load(f, allow_pickle=True)
        residues = d["residues"]
        targets = [i for i, r in enumerate(residues)
                   if r["name"] in PHOSPHO_PARENT]
        out = dst_struct / f.name

        if not targets:
            if not out.exists():
                try:
                    out.hardlink_to(f.resolve())
                except (OSError, AttributeError):
                    shutil.copy2(f, out)
            # Count what HAPPENED, not which branch was taken. The first
            # version incremented a counter called n_linked here and printed
            # "records hard-linked unchanged: 1066" -- on Lustre every one of
            # them had fallen through to copy2, st_nlink was 1, and each typed
            # dataset cost a full 104 MB. The report repeated that number, and
            # an audit caught it. A counter that cannot be wrong is worth the
            # two stat calls.
            try:
                if out.stat().st_nlink > 1:
                    n_linked += 1
                else:
                    n_copied += 1
            except OSError:
                n_copied += 1
            continue

        arrays = {k: d[k] for k in d.files}
        residues = arrays["residues"].copy()
        atoms = arrays["atoms"]

        for i in targets:
            r = residues[i]
            code = str(r["name"])
            target = (PHOSPHO_PARENT[code] if a.mode == "treatment"
                      else SHAM_TARGET)
            start, num = int(r["atom_idx"]), int(r["atom_num"])
            names = [atom_name(x) for x in atoms["name"][start:start + num]]

            if "CA" not in names:
                problems.append(f"{f.stem} res {i} ({code}): no CA atom; "
                                f"atoms={names}")
                continue
            if target not in const.token_ids:
                problems.append(f"{f.stem}: no token for {target}")
                continue

            residues[i]["res_type"] = const.token_ids[target]
            residues[i]["is_standard"] = True
            residues[i]["atom_center"] = start + names.index("CA")
            residues[i]["atom_disto"] = (
                start + names.index("CB") if "CB" in names
                else start + names.index("CA"))
            n_res += 1

        arrays["residues"] = residues
        # savez_compressed, not savez: the source files are compressed, and
        # writing them back uncompressed doubled every rewritten record
        # (79,746 -> 159,144 bytes). Nothing reads these differently.
        np.savez_compressed(out, **arrays)
        n_typed += 1
        changed_records.append(f.stem)

    if problems:
        print(f"!! {len(problems)} problem(s):")
        for p in problems[:10]:
            print(f"   {p}")
        return 1

    print(f"mode={a.mode}  ->  {a.dst}")
    print(f"  records hard-linked unchanged  : {n_linked}")
    print(f"  records COPIED unchanged       : {n_copied}"
          + ("   (hardlink_to unsupported here, so each dataset is a full "
             "copy)" if n_copied else ""))
    print(f"  records rewritten             : {n_typed}")
    print(f"  residues retyped              : {n_res}")
    print(f"  rewritten records             : {' '.join(changed_records)}")

    # Verify by reading back, not by trusting the writes above.
    bad = []
    for rid in changed_records:
        d = np.load(dst_struct / f"{rid}.npz", allow_pickle=True)
        s = np.load(src_struct / f"{rid}.npz", allow_pickle=True)
        res, atoms = d["residues"], d["atoms"]
        if not np.array_equal(d["atoms"], s["atoms"]):
            bad.append(f"{rid}: atoms array changed")
        if not np.array_equal(d["coords"], s["coords"]):
            bad.append(f"{rid}: coords changed")
        for i, r in enumerate(res):
            if str(r["name"]) not in PHOSPHO_PARENT:
                continue
            want = (PHOSPHO_PARENT[str(r["name"])] if a.mode == "treatment"
                    else SHAM_TARGET)
            got = const.tokens[int(r["res_type"])]
            if got != want:
                bad.append(f"{rid} res {i}: res_type {got} != {want}")
            if not bool(r["is_standard"]):
                bad.append(f"{rid} res {i}: is_standard still False")
            cn = atom_name(atoms["name"][int(r["atom_center"])])
            if cn != "CA":
                bad.append(f"{rid} res {i}: atom_center is {cn}, not CA")
            sr = s["residues"][i]
            if int(r["atom_num"]) != int(sr["atom_num"]):
                bad.append(f"{rid} res {i}: atom_num changed")

    if bad:
        print(f"\n!! VERIFICATION FAILED, {len(bad)} issue(s):")
        for b in bad[:12]:
            print(f"   {b}")
        return 1
    print(f"  verified: atoms and coords byte-identical to source; every "
          f"retyped residue reads back as {'parent' if a.mode == 'treatment' else SHAM_TARGET}, "
          f"is_standard True, atom_center on CA, atom_num unchanged")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
