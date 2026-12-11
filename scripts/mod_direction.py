"""Does declaring the modification move the peptide TOWARD the crystal?

This is the question protenix_score.py cannot answer. Its chemical-response
block measures the DISTANCE between the mod and nomod predictions and compares
it with sampler noise. A large ratio there says the model noticed the
modification. It says nothing about whether noticing helped, because a distance
is unsigned: moving 1.2 A toward the deposit and moving 1.2 A away from it give
the same ratio and the same verdict line, "RESPONDS to chemistry".

So this script takes the sign. For each record,

    delta = median RMSD(nomod arm) - median RMSD(mod arm)

against the same deposit, in the same 180 alpha1/alpha2 CA frame. Positive
means declaring the modification brought the peptide closer to the crystal;
negative means it pushed it away. The reference scale is the within-arm
sampling spread, so "moved a lot in no useful direction" is distinguishable
from "did not move".

A record appearing in two families (7S8A in cf1 and epr, 7CIR/7CIS/7DYN in cf0
and zhao) is reported once per family on purpose. Those pairs are a continuity
check: cf0 and cf1 were staged by scripts/stage_msa_from_match.py, which copies
an alignment from a byte-identical chain, while zhao and epr use alignments
generated for them directly. If the staged arms disagree with the generated
ones, the staging is wrong and nothing else here can be trusted.

CHEMISTRY GROUPING. Phosphorylation (SEP/TPO/PTR) ADDS a phosphate: four atoms
and two negative charges onto a small polar side chain. Citrullination (CIR)
SUBSTITUTES: one NH2 becomes a carbonyl oxygen on an arginine, deleting a
positive charge at nearly constant volume. Those are not perturbations of
comparable size, so a smaller response to CIR is partly expected on input-delta
grounds alone and the comparison is reported with that stated, not as a clean
contrast.

Usage:
    python3 -I scripts/mod_direction.py --root runs/mol1
"""

from __future__ import annotations

import argparse
import itertools
import json
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, "scripts")
from protenix_score import acc_vs_deposit, collect, deposit, pred_ca, pred_vs_pred

# Records whose only modification is on the peptide, by chemistry. Taken from
# the same lists the inputs were built from; a record not named here is
# reported as "?" rather than silently grouped.
CHEM = {
    "cir": {"3b3i", "3b6s", "3dtx", "3ft2", "3hcv"},
    "sep": {"3bgm", "3bh8", "3bh9", "3bhb", "3fqr", "3fqu", "3fqx", "4nnx",
            "4no2", "4no3", "5ieh", "7cir", "7cis", "7dyn", "7rzj", "7s7f",
            "7s8a", "7s8e", "7s79"},
    "fme": {"1mhc", "7lfi", "7lfj", "7lfk", "7lfl", "7lfm"},
}
UNMODIFIED = {"7ciq", "7rzd", "7s8f"}


def chem_of(rid: str) -> str:
    if rid in UNMODIFIED:
        return "none"
    for k, v in CHEM.items():
        if rid in v:
            return k
    return "?"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/mol1")
    ap.add_argument("--structures", default="data/processed/structures")
    ap.add_argument("--selection", default="data/chain_selection.json")
    a = ap.parse_args()

    sel_all = json.loads(Path(a.selection).read_text())
    struct_dir = Path(a.structures)
    found = collect(Path(a.root))
    if not found:
        print(f"!! no predictions under {a.root}")
        return 1

    rows = []
    print("Signed effect of declaring the modification, peptide CA RMSD vs "
          "deposit")
    print("delta > 0: the modification moved the peptide TOWARD the crystal.\n")
    print("%-9s %-7s %-5s %8s %8s %8s %8s %7s"
          % ("family", "record", "chem", "nomod", "mod", "delta", "noise",
             "|d|/noise"))
    for fam, jobs in sorted(found.items()):
        loaded = {}
        for name, paths in sorted(jobs.items()):
            try:
                loaded[name] = [pred_ca(p) for p in paths]
            except ValueError as e:
                print(f"  !! {fam}/{name}: {e}")
        for rid in sorted({n.rsplit("_", 1)[0] for n in loaded}):
            m, n = loaded.get(f"{rid}_mod"), loaded.get(f"{rid}_nomod")
            if not m or not n:
                continue
            dep = deposit(rid, sel_all, struct_dir)
            if dep is None:
                print(f"  !! {fam}/{rid}: no deposit")
                continue
            acc = {}
            for tag, grp in (("mod", m), ("nomod", n)):
                vals = []
                for pr in grp:
                    try:
                        vals.append(acc_vs_deposit(pr, dep)[0])
                    except ValueError:
                        pass
                if not vals:
                    break
                acc[tag] = st.median(vals)
            if len(acc) < 2:
                print(f"  !! {fam}/{rid}: not scorable against the deposit")
                continue
            within = []
            for grp in (m, n):
                for x, y in itertools.combinations(range(len(grp)), 2):
                    try:
                        within.append(pred_vs_pred(grp[x], grp[y]))
                    except ValueError:
                        pass
            noise = st.median(within) if within else float("nan")
            delta = acc["nomod"] - acc["mod"]
            rows.append((fam, rid, chem_of(rid), delta, noise))
            print("%-9s %-7s %-5s %8.3f %8.3f %+8.3f %8.3f %7.1f"
                  % (fam, rid, chem_of(rid), acc["nomod"], acc["mod"], delta,
                     noise, abs(delta) / noise if noise == noise else 0.0))

    # One record per chemistry, deduplicated across families: the overlapping
    # records must not be counted twice in the sign test.
    seen: dict[str, tuple[str, float]] = {}
    for fam, rid, chem, delta, noise in rows:
        seen.setdefault(rid, (chem, delta))
    mods = [(r, c, d) for r, (c, d) in seen.items() if c not in ("none", "?")]
    if not mods:
        return 0
    print("\nDISTINCT MODIFIED RECORDS: %d" % len(mods))
    better = [d for _, _, d in mods if d > 0]
    worse = [d for _, _, d in mods if d < 0]
    print("  moved toward the crystal : %d" % len(better))
    print("  moved away from it       : %d" % len(worse))
    print("  median delta             : %+.3f A" % st.median(
        [d for _, _, d in mods]))
    print("  mean |delta|             : %.3f A" % (
        sum(abs(d) for _, _, d in mods) / len(mods)))
    for chem in sorted({c for _, c, _ in mods}):
        sub = [d for _, c, d in mods if c == chem]
        print("  %-4s n=%d  median %+.3f A  mean |delta| %.3f A"
              % (chem, len(sub), st.median(sub),
                 sum(abs(d) for d in sub) / len(sub)))
    print("\nA model that uses the modification to predict better would put "
          "most records")
    print("on the positive side. Movement with no sign preference is "
          "sensitivity without")
    print("competence -- the finding, not a bug in this script.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
