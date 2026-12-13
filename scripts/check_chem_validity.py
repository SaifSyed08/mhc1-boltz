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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", help="a run directory to walk for *.pdb")
    ap.add_argument("--max-show", type=int, default=3)
    ap.add_argument("--self-test", action="store_true")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.root:
        print("!! --root or --self-test required")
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
