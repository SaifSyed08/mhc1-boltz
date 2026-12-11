"""The accuracy arm: does typing a phospho residue as its parent predict better?

THREE ARMS, one dataset each, identical in every other respect.

  off        data/processed                    SEP tokenized per-atom, res_type UNK
  treatment  data/processed_typed_treatment    SEP typed as SER, is_standard True
  sham       data/processed_typed_sham         SEP typed as TRP, is_standard True

THE TRAP THIS SCRIPT NOW REFUSES TO WALK INTO
---------------------------------------------
The first version of this script reported `off -> treatment` on `pep_rmsd` and
produced a headline that an audit then refuted. `src/peptide_rmsd.py:192` picks
each CA through the FRAME index, after filtering on `frame_resolved_mask`. A
non-standard residue has no resolved frame, so in the `off` arm **the modified
residue's CA is dropped from the metric entirely**:

    record   n_pep_ca  off / treatment
    7cir        9 / 10
    7cis        7 /  9      <- two SEP, two atoms missing
    7dyn        8 / 10      <- two SEP, two atoms missing
    7rzj        8 /  9

So `off` is scored on 7-9 peptide CA where the typed arms are scored on 9-10,
and the extra atoms are precisely the modified residues -- the hardest ones.
Typing the residue does not only change the model's input, it changes what the
METRIC MEASURES, and the two effects were being reported as one number.

`pep_rmsd_all` and `pep_internal_all` pick CA by atom NAME instead, and their
counts are identical in all three arms. On the matched metric the headline
reverses to nothing: median `off - treatment` goes from -0.14 A to **+0.03 A**.

Therefore: this script now ASSERTS that the atom counts match before reporting
any cross-arm difference on a metric, and refuses the ones that do not. A
scope-mismatched comparison is not a weak result, it is a different measurement.

`treatment` vs `sham` is unaffected -- both set `is_standard=True`, so their
counts, token counts and frames are identical and only the residue's identity
differs. It is the only contrast here that was ever clean, and the audit's
recount agrees with the original numbers to the digit.

WHAT THIS CAN SEE AT ALL

  validation_ids.txt   99 records,  7 phosphorylated
  test_ids.txt         71 records,  0 phosphorylated
  train_ids.txt       914 records, 11 phosphorylated

The test split holds no phospho record, so it cannot be used. The signal lives
in 7 paired records; the other 92 are byte-identical across arms and are the
null channel. With n = 7, an exact two-sided sign test gives p = 1.0 for 4-of-7,
0.45 for 5-of-7 and 0.125 for 6-of-7: nothing short of 7-of-7 reaches p < 0.05.
Those p-values are printed beside every count so no row can be quoted as a
direction without them.

Usage:
    python3 -I scripts/typing_accuracy_arms.py
"""

from __future__ import annotations

import argparse
import json
import math
import statistics as st
from pathlib import Path

PHOSPHO_VAL = ["7cir", "7cis", "7dyn", "7rzj", "7s7f", "7s8a", "7s8e"]
ARMS = ("off", "treatment", "sham")

# metric -> the jsonl field holding the per-record atom count it was computed
# over. A metric with no count field cannot be checked and is not reported
# across arms that differ in tokenization.
SCOPE = {
    "pep_rmsd":          "n_pep_ca",
    "pep_internal":      "n_pep_ca",
    "pep_rmsd_all":      "n_pep_ca_all",
    "pep_internal_all":  "n_pep_ca_all",
    "ca_rmsd":           "n_all_ca",
    "groove_rmsd":       "n_groove_ca",
}
AGGS = (("median", st.median), ("best", min))


def binom_two_sided(k: int, n: int) -> float:
    """Exact two-sided sign-test p for k successes of n, p0 = 0.5."""
    def c(a, b):
        return math.comb(a, b)
    tot = 2.0 ** n
    k = min(k, n - k)
    tail = sum(c(n, i) for i in range(0, k + 1)) / tot
    return min(1.0, 2.0 * tail)


def load(arm_dir: Path) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    for f in sorted(arm_dir.glob("val_peptide_rank*.jsonl")):
        for line in f.read_text().splitlines():
            if not line.strip():
                continue
            d = json.loads(line)
            rid = str(d["record_id"]).lower()
            if rid in rows:
                raise SystemExit(f"!! {arm_dir.name}: {rid} appears twice")
            rows[rid] = d
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--prefix", default="typed_")
    a = ap.parse_args()
    root = Path(a.root)

    arms = {}
    for arm in ARMS:
        d = root / f"{a.prefix}{arm}"
        if not d.is_dir():
            print(f"!! no {d}")
            return 1
        arms[arm] = load(d)
    common = sorted(set.intersection(*(set(v) for v in arms.values())))
    phos = [r for r in common if r in PHOSPHO_VAL]
    null = [r for r in common if r not in PHOSPHO_VAL]
    print("records in all three arms: %d   phospho: %d   null channel: %d"
          % (len(common), len(phos), len(null)))
    missing = sorted(set(PHOSPHO_VAL) - set(common))
    if missing:
        print("  !! MISSING phospho records: %s" % " ".join(missing))

    # ---- 1. the null channel, over EVERY field --------------------------
    print("\nNULL CHANNEL: the %d non-phospho records, compared field by field "
          "across" % len(null))
    print("all three arms -- every key, including every per-sample list, not "
          "just the RMSDs.")
    bad = 0
    keys = sorted(set().union(*(set(arms[x][null[0]]) for x in ARMS))) \
        if null else []
    for r in null:
        for k in keys:
            v = [arms[x][r].get(k) for x in ARMS]
            if v[0] != v[1] or v[0] != v[2]:
                if bad < 10:
                    print("  !! %s / %s: %r" % (r, k, v))
                bad += 1
    print("  %d field mismatch(es) over %d records x %d fields"
          % (bad, len(null), len(keys)))
    if bad == 0:
        print("  -> bit-identical. The run is deterministic, so a nonzero "
              "phospho difference")
        print("     is caused by the retyping and by nothing else.")
    else:
        print("  -> NOT deterministic. Nothing below is attributable.")

    # ---- 2. scope check, before any cross-arm number --------------------
    print("\nSCOPE CHECK. A metric whose atom count differs between arms is "
          "measuring")
    print("different things in them, and its cross-arm difference is not a "
          "result.\n")
    print("  %-18s %-10s %s" % ("metric", "count key", "off / treatment / sham"
                                " per phospho record"))
    scoped: dict[str, bool] = {}
    for metric, ckey in SCOPE.items():
        cols, ok = [], True
        for r in phos:
            c = tuple(arms[x][r].get(ckey) for x in ARMS)
            cols.append("/".join(str(y) for y in c))
            if len(set(c)) != 1:
                ok = False
        scoped[metric] = ok
        print("  %-18s %-10s %s  %s"
              % (metric, ckey, " ".join(cols),
                 "MATCHED" if ok else "<- MISMATCHED, off vs typed"))

    # trt vs sham is always matched (both is_standard True); off vs typed is
    # the pair that can break, so report the two contrasts separately.
    contrasts = (("off-trt", "off", "treatment"),
                 ("trt-sham", "treatment", "sham"))

    print("\nRESULTS. Positive means the FIRST arm is worse (RMSD, lower is "
          "better), i.e.")
    print("positive off-trt = typing helped. p is an exact two-sided sign "
          "test, n = %d." % len(phos))
    for metric in SCOPE:
        print("\n  %s%s" % (metric,
                            "" if scoped[metric] else "   [SCOPE MISMATCHED]"))
        for label, x, y in contrasts:
            matched = scoped[metric] or label == "trt-sham"
            if not matched:
                print("    %-9s  REFUSED: %s differs between %s and %s, so "
                      "this difference" % (label, SCOPE[metric], x, y))
                print("               %s" % "is a change of metric, not of "
                      "accuracy. Use the _all variant.")
                continue
            for aggname, fn in AGGS:
                d = [fn(arms[x][r][metric]) - fn(arms[y][r][metric])
                     for r in phos]
                worse = sum(1 for v in d if v < 0)
                print("    %-9s %-7s median %+0.4f   second arm better on "
                      "%d/%d  (p = %.4f)"
                      % (label, aggname, st.median(d), worse, len(d),
                         binom_two_sided(worse, len(d))))

    print("\nPER-RECORD, on the two scope-matched peptide metrics:")
    for metric in ("pep_rmsd_all", "pep_internal_all"):
        print("\n  %s (median over 3 samples)" % metric)
        print("    %-6s %9s %9s %9s %11s %11s %5s"
              % ("record", "off", "treat", "sham", "off-trt", "trt-sham",
                 "n_SEP"))
        for r in phos:
            v = {x: st.median(arms[x][r][metric]) for x in ARMS}
            print("    %-6s %9.4f %9.4f %9.4f %+11.4f %+11.4f %5s"
                  % (r, v["off"], v["treatment"], v["sham"],
                     v["off"] - v["treatment"],
                     v["treatment"] - v["sham"],
                     2 if r in ("7cis", "7dyn") else 1))

    print("\nHOW TO READ. off -> treatment bundles FOUR changes: residue "
          "identity,")
    print("tokenization granularity, the token's representative atom "
          "(per-atom -> CA),")
    print("and the frame mask. treatment -> sham changes identity ALONE and is "
          "the only")
    print("attributable contrast here. At n = 7 nothing short of 7/7 reaches "
          "p < 0.05.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
