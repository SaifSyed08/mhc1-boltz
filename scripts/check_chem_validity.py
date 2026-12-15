#!/usr/bin/env python3
"""CHEMICAL-VALIDITY GATE. Refuse an arm whose molecules are not molecules.

WHY THIS EXISTS. Two reports and several hundred samples of this project rested
on predictions with broken chemistry, and nothing caught it:

  * The parent-TYPED arms place the phosphate 3.9-4.2 A from the serine oxygen
    it is covalently bonded to -- detached in 120/120 samples. Typing a modified
    residue as a standard parent collapses its atoms into ONE token, so every
    intra-residue bond becomes a self-loop and OG-P survives only in a
    potentials term that `--no_potentials` switches off.
  * EVERY phospho arm, typed or not, carries a broken PEPTIDE BACKBONE, while
    every non-phospho arm is clean: sep4_sep6 had 0/20 intact samples and a
    0.972 A C-N bond. The headline comparison of this project was therefore
    broken structures measured against intact ones.

A bond-length check costs ten lines and would have caught both on the first arm
of the first run. It is a gate, not a diagnostic: exit code is nonzero if any
arm fails, so a SLURM script can refuse to go on.

WHAT IS CHECKED, with the reason each bound is what it is:
  backbone C(i)-N(i+1)   1.20-1.45 A   a peptide bond; 1.33 is canonical
  phosphoester O-P       1.35-1.75 A   SEP OG-P, TPO OG1-P, PTR OH-P; 1.54 ideal
Both are hard covalent bonds whose length is set by chemistry, not conformation,
so a violation is a defect and never a pose.

SELF-CHECK WITH TEETH: a synthetic residue pair built AT a known-bad distance
must be rejected, and the same pair at a canonical distance must be accepted.
Checking only real files would pass for any predicate, including one that always
returns True -- which is the failure mode this whole script exists to remove.
"""
import argparse
import glob
import sys
from pathlib import Path

import numpy as np

CN_MIN, CN_MAX = 1.20, 1.45
OP_MIN, OP_MAX = 1.35, 1.75
PHOSPHO = {"SEP": "OG", "TPO": "OG1", "PTR": "OH"}


def read_pdb(path):
    out = {}
    for ln in open(path):
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        ch = ln[21].strip() or "A"
        ri = int(ln[22:26])
        an = ln[12:16].strip()
        out.setdefault(ch, {}).setdefault(ri, {"name": ln[17:20].strip()})[an] = (
            np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]))
    return out


def peptide_chain(st):
    """The shortest chain with 8-12 residues; None if there is no such chain."""
    cands = [(len(v), k) for k, v in st.items() if 8 <= len(v) <= 12]
    return min(cands)[1] if cands else None


def violations(st):
    """Every covalent-bond violation in one structure, as readable strings."""
    bad = []
    pep = peptide_chain(st)
    if pep is None:
        return ["no peptide chain of 8-12 residues found"]
    nums = sorted(st[pep])
    for i in range(len(nums) - 1):
        a = st[pep][nums[i]].get("C")
        b = st[pep][nums[i + 1]].get("N")
        if a is None or b is None:
            bad.append(f"missing backbone atom at {nums[i]}/{nums[i + 1]}")
            continue
        d = float(np.linalg.norm(a - b))
        if not CN_MIN <= d <= CN_MAX:
            bad.append(f"C{nums[i]}-N{nums[i + 1]} {d:.3f}")
    for ch, rs in st.items():
        for rn, at in rs.items():
            o = PHOSPHO.get(at.get("name", ""))
            if o is None:
                continue
            if o not in at or "P" not in at:
                bad.append(f"{at['name']}{rn} missing {o} or P")
                continue
            d = float(np.linalg.norm(at[o] - at["P"]))
            if not OP_MIN <= d <= OP_MAX:
                bad.append(f"{at['name']}{rn} {o}-P {d:.3f} DETACHED")
    return bad


def self_test():
    def synth(cn, op):
        """A 10-residue chain laid out on the x axis so that C(i)-N(i+1) is
        EXACTLY `cn`. My first version put N(i+1) on top of C(i), giving 0.000 A
        -- and the self-check caught it, which is the point of writing the
        fixture to be checkable rather than assumed. Residue i spans
        N at i*step, CA at +1.5, C at +3.0, with step = 3.0 + cn, so the gap
        from C(i) to N(i+1) is step - 3.0 = cn."""
        step = 3.0 + cn
        chain = {}
        for i in range(1, 11):
            base = float(i) * step
            chain[i] = {"name": "ALA",
                        "N": np.array([base, 0.0, 0.0]),
                        "CA": np.array([base + 1.5, 0.0, 0.0]),
                        "C": np.array([base + 3.0, 0.0, 0.0])}
        return {"B": chain,
                "C": {4: {"name": "SEP", "OG": np.zeros(3),
                          "P": np.array([op, 0.0, 0.0])}}}
    ok = violations(synth(1.33, 1.54))
    assert ok == [], ok
    bad_cn = violations(synth(0.97, 1.54))
    assert any("C" in v and "-N" in v for v in bad_cn), bad_cn
    bad_op = violations(synth(1.33, 3.95))
    assert any("DETACHED" in v for v in bad_op), bad_op
    print("  self-test: canonical geometry accepted (0 violations); "
          f"a 0.97 A peptide bond rejected ({len(bad_cn)} found); "
          "a 3.95 A phosphoester rejected as DETACHED.")
    print("  passes: the predicate distinguishes good from bad, so it is not "
          "vacuously true.")
    return 0


def read_dump(rid, arm_dir, k):
    """One sample of an EVAL-path dump, in the same shape `violations` expects.

    ADDED 2026-12-13. The gate previously read only `.pdb`, which is what the
    `boltz predict` path writes. The training/validation path writes
    `structures/<rid>/coords.npz`, which holds coordinates and NO atom names, so
    every arm run through `ls6_eval_val99.slurm` -- the keyed-noise arms and the
    atom-typing arms among them -- was ungateable. That is a hole in a
    pre-registration that says validity gates the arm, so it is closed here
    rather than worked around.

    Identity is reconstructed with `score_phosbench.Rec`, which already owns the
    mask remap (masked chains are absent from the dump, so source and dumped
    atom indices differ) and an order check that compares truth against the
    source npz by rigid superposition. The order check is run and a failure is
    fatal: without it every atom index below could silently refer to the wrong
    atom, and the gate would report clean geometry for a scrambled molecule.

    Reuses `violations()` unchanged, so there is ONE predicate and one set of
    bounds, self-tested in one place.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from score_phosbench import Rec

    r = Rec(rid, arm_dir)
    good, msg = r.order_ok()
    if not good:
        raise ValueError(f"{rid}: atom order unverified ({msg})")
    xyz = r.pred[k]
    # FINITENESS, explicitly. `violations` tests `not MIN <= d <= MAX`, and for a
    # NaN distance that comparison is False, so `not False` flags it -- but only
    # by luck of how the bound is written, and the inverted form would pass a NaN
    # silently. numpy on the Mac also emits spurious Accelerate-BLAS matmul
    # warnings here, which is exactly the situation where a real non-finite value
    # would be dismissed as noise. So check it rather than reason about it.
    if not np.isfinite(xyz).all():
        raise ValueError(
            f"{rid}#{k}: {int((~np.isfinite(xyz)).sum())} non-finite coordinate "
            f"components in the dump; refusing to bond-check them"
        )
    st = {}
    for ci, c in enumerate(r.ch):
        if not r.mask[ci] or int(c["mol_type"]) != 0:
            continue
        key = str(ci)
        r0, rn = int(c["res_idx"]), int(c["res_num"])
        for pos in range(rn):
            res = r.res[r0 + pos]
            a0, an = int(res["atom_idx"]), int(res["atom_num"])
            entry = {"name": r.rn[r0 + pos]}
            for j in range(a0, a0 + an):
                nj = int(r.remap[j])
                if nj >= 0:
                    entry[r.an[j]] = xyz[nj]
            st.setdefault(key, {})[pos + 1] = entry
    return st


def read_truth(rid, arm_dir):
    """The CRYSTAL, in the same shape `violations` expects -- for calibrating the windows.

    ADDED 2026-12-14, after the capacity arms all "FAILED" at 47-63/100 intact INCLUDING the
    pretrained model, with every violation marginal (C-N of 1.15-1.18 or 1.46 against a
    1.20-1.45 window). A predicate that has never been run on the crystals cannot distinguish
    "the model breaks bonds" from "the window is too narrow for this record", and the earlier
    calibration (`check_residue_bonds.py --truth 7cir,7dyn,4nnx`) was a DIFFERENT script with
    different thresholds and did not include 4nny.

    Differs from read_dump in exactly one way: `xyz = r.true` instead of `r.pred[k]`.

    CORRECTED: an earlier version of this docstring asserted that truth lives in SOURCE
    atom-index space and indexed it directly. That is wrong. `Rec.true` is read from the same
    coords.npz as `pred` and has length `n_kept`, the DUMP space, and `Rec.atom_idx` returns
    `remap[j]` for the same reason. Indexing it with raw source ranges raised IndexError at
    3131/3131 rather than mis-pairing atoms silently, which is the only reason the wrong claim
    did not become a wrong number.
    """
    sys.path.insert(0, str(Path(__file__).resolve().parent))   # read_dump does this too
    from score_phosbench import Rec            # local, exactly as read_dump imports it
    r = Rec(rid, arm_dir)
    xyz = r.true
    if not np.isfinite(xyz).all():
        raise ValueError(f"{rid}: non-finite coordinates in the crystal; refusing")
    st = {}
    for ci, c in enumerate(r.ch):
        if not r.mask[ci] or int(c["mol_type"]) != 0:
            continue
        key = str(ci)
        r0, rn = int(c["res_idx"]), int(c["res_num"])
        for pos in range(rn):
            res = r.res[r0 + pos]
            a0, an = int(res["atom_idx"]), int(res["atom_num"])
            entry = {"name": r.rn[r0 + pos]}
            for j in range(a0, a0 + an):
                nj = int(r.remap[j])
                if nj >= 0:
                    entry[r.an[j]] = xyz[nj]
            st.setdefault(key, {})[pos + 1] = entry
    return st


def calibrate(ids, arm_dir):
    """Run the predicate on the crystals. Any violation here indicts the WINDOW."""
    print(f"CALIBRATION: the predicate applied to the crystals themselves")
    print(f"  windows: C-N {CN_MIN}-{CN_MAX} A, phosphoester O-P {OP_MIN}-{OP_MAX} A")
    bad_total = 0
    unread = []
    for rid in ids:
        try:
            v = violations(read_truth(rid, arm_dir))
        except Exception as e:
            # NOT the same as a rejected crystal: unreadable says nothing about the window.
            # Counting them together produced "the window is wrong" from a NameError.
            print(f"  {rid}: !! COULD NOT READ -- {type(e).__name__}: {e}")
            unread.append(rid)
            continue
        if v:
            bad_total += len(v)
            print(f"  {rid}: {len(v)} VIOLATION(S) IN THE CRYSTAL -> the window is wrong "
                  f"for this record, not the model")
            for x in v[:8]:
                print(f"      {x}")
        else:
            print(f"  {rid}: clean -- the window admits this crystal")
    print()
    if unread:
        print(f"!! {len(unread)} CRYSTAL(S) UNREADABLE: {', '.join(unread)}. The calibration")
        print("   did not run on them, so the window is neither vindicated nor indicted --")
        print("   this is a broken calibration, not a result about the predicate.")
    if bad_total:
        print("!! THE PREDICATE REJECTS AT LEAST ONE CRYSTAL. Any 'intact n/N' computed with")
        print("   it is not a statement about the model. Do not quote the chemistry column")
        print("   until the window is widened to admit every crystal in the comparison.")
    elif not unread:
        print("ok  every crystal passes: a model failure measured with this window is a")
        print("    statement about the model.")
    return bad_total + len(unread)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", help="a run directory to walk for *.pdb")
    ap.add_argument("--dumps", nargs="+", default=None,
                    help="eval-path arm dirs, e.g. runs/eval_val99/keyed_on_r1")
    ap.add_argument("--ids", default=None,
                    help="file of record ids; default = every record in the arm")
    ap.add_argument("--max-show", type=int, default=3)
    ap.add_argument("--calibrate", metavar="IDS",
                    help="Run the predicate on the CRYSTALS for these comma-separated ids "
                         "and report whether the windows admit them. A window that rejects a "
                         "crystal cannot be used to judge a model.")
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.calibrate:
        ids = [x.strip() for x in a.calibrate.split(',') if x.strip()]
        root = (a.dumps[0] if a.dumps else a.root)
        sys.exit(1 if calibrate(ids, root) else 0)
    if a.self_test:
        return self_test()

    if a.dumps:
        self_test()          # the predicate must be shown to have teeth first
        rc = 0
        print()
        print(f"{'arm':<20}{'intact':>10}  worst violations")
        for arm_dir in a.dumps:
            sdir = Path(arm_dir) / "structures"
            if not sdir.is_dir():
                print(f"{Path(arm_dir).name:<20}{'--':>10}  no structures/ dir"
                      f"   <-- FAILS")
                rc = 1
                continue
            ids = ([l.strip() for l in open(a.ids) if l.strip()] if a.ids
                   else sorted(p.name for p in sdir.iterdir() if p.is_dir()))
            if not ids:
                print(f"{Path(arm_dir).name:<20}{'--':>10}  no records -- "
                      f"refusing to call an empty search clean   <-- FAILS")
                rc = 1
                continue
            good = total = 0
            unread_recs = []
            shown = []
            for rid in ids:
                try:
                    import numpy as _np
                    n = len(_np.load(sdir / rid / "coords.npz")["pred"])
                except Exception as exc:                      # noqa: BLE001
                    # THE DENOMINATOR MUST NOT SHRINK. This skipped the record without
                    # counting it, so an arm with one unreadable record out of ten printed
                    # "48/48" -- a complete-looking pass over 90% of the data -- and the
                    # FAILS marker did not fire, because good == total held trivially. The
                    # record is now counted as unreadable and named in the line.
                    unread_recs.append(rid)
                    shown.append(f"{rid}: unreadable ({exc})")
                    rc = 1
                    continue
                for k in range(n):
                    total += 1
                    try:
                        v = violations(read_dump(rid, arm_dir, k))
                    except Exception as exc:                  # noqa: BLE001
                        v = [f"{type(exc).__name__}: {exc}"]
                    if v:
                        if len(shown) < a.max_show:
                            shown.append(f"{rid}#{k}: {v[0]}")
                    else:
                        good += 1
            flag = ("" if good == total and total and not unread_recs
                    else "   <-- FAILS")
            cover = (f"{good:>5}/{total:<4}" if not unread_recs
                     else f"{good}/{total} of {len(ids) - len(unread_recs)}/{len(ids)} recs")
            print(f"{Path(arm_dir).name:<20}{cover:>10}  " +
                  ("; ".join(shown) if shown else "clean") + flag)
            if good != total or not total:
                rc = 1
        print()
        print("EXIT 1: at least one arm contains chemically invalid structures."
              if rc else "EXIT 0: every sample of every record passes.")
        return rc

    if not a.root:
        print("!! --root, --dumps or --self-test required")
        return 2
    arms = {}
    for f in sorted(glob.glob(f"{a.root}/**/*.pdb", recursive=True)):
        arm = Path(f).parent.name
        arms.setdefault(arm, []).append(f)
    if not arms:
        print(f"!! no .pdb under {a.root} -- refusing to report success on "
              f"an empty search (note: Boltz writes .pdb, not .cif)")
        return 2
    rc = 0
    print(f"{'arm':<14}{'intact':>10}  worst violations")
    for arm, fs in sorted(arms.items()):
        good, shown = 0, []
        for f in fs:
            v = violations(read_pdb(f))
            if v:
                if len(shown) < a.max_show:
                    shown.append(f"{Path(f).name}: {v[0]}")
            else:
                good += 1
        flag = "" if good == len(fs) else "   <-- FAILS"
        print(f"{arm:<14}{good:>5}/{len(fs):<4}  " +
              ("; ".join(shown) if shown else "clean") + flag)
        if good != len(fs):
            rc = 1
    print()
    print("EXIT 1: at least one arm contains chemically invalid structures."
          if rc else "EXIT 0: every structure passes.")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
