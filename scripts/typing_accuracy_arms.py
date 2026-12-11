"""The accuracy arm: does typing a phospho residue as its parent predict better?

THREE ARMS, one dataset each, identical in every other respect.

  off        data/processed                    SEP tokenized per-atom, res_type UNK
  treatment  data/processed_typed_treatment    SEP typed as SER, is_standard True
  sham       data/processed_typed_sham         SEP typed as TRP, is_standard True

scripts/retype_processed.py builds the two typed copies and hard-links the 1,066
records it does not touch, so the arms differ in the `residues` array of 18 npz
files and in nothing else. Atom coordinates and the atom array are byte-identical
in all three.

WHAT THIS CAN AND CANNOT SEE, stated before the numbers because the honest n is
much smaller than "99 records":

  validation_ids.txt   99 records,  7 phosphorylated
  test_ids.txt         71 records,  0 phosphorylated
  train_ids.txt       914 records, 11 phosphorylated

The test split contains no phospho record at all, so it cannot be used. The
signal lives in **7 paired records**. The other 92 are hard-linked and therefore
byte-identical across arms; they are the NULL CHANNEL, and they are the first
thing this script reports. If they move, the run is not deterministic and no
7-record difference can be read against them.

sham exists so that `sham -> treatment` isolates identity. Both typed arms set
is_standard True and so share the same tokenization granularity and frames; only
the residue's identity differs. `off -> treatment` conflates identity with the
granularity change and cannot be attributed.

Usage:
    python3 -I scripts/typing_accuracy_arms.py
"""

from __future__ import annotations

import argparse
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

PHOSPHO_VAL = ["7cir", "7cis", "7dyn", "7rzj", "7s7f", "7s8a", "7s8e"]
ARMS = ("off", "treatment", "sham")
# Lower is better for these; higher is better for the lddt metrics.
KEYS = ("pep_rmsd", "groove_rmsd", "ca_rmsd", "pep_internal")


def load(arm_dir: Path) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    for f in sorted(arm_dir.glob("val_peptide_rank*.jsonl")):
        for line in f.read_text().splitlines():
            line = line.strip()
            if not line:
                continue
            d = json.loads(line)
            rid = str(d["record_id"]).lower()
            if rid in rows:
                # Two ranks reporting the same record would double-count it and
                # silently halve the effective n of every mean below.
                raise SystemExit(f"!! {arm_dir.name}: {rid} appears twice")
            rows[rid] = d
    return rows


def best(d: dict, key: str) -> float | None:
    v = d.get(key)
    if isinstance(v, list) and v:
        return min(float(x) for x in v)
    return None


def med(d: dict, key: str) -> float | None:
    v = d.get(key)
    if isinstance(v, list) and v:
        return st.median(float(x) for x in v)
    return None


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
    print("records in all three arms: %d" % len(common))
    for arm in ARMS:
        extra = sorted(set(arms[arm]) - set(common))
        if extra:
            print("  !! %s has %d record(s) the others lack: %s"
                  % (arm, len(extra), " ".join(extra)))

    phos = [r for r in common if r in PHOSPHO_VAL]
    null = [r for r in common if r not in PHOSPHO_VAL]
    missing = sorted(set(PHOSPHO_VAL) - set(common))
    print("phosphorylated records present: %d of %d%s"
          % (len(phos), len(PHOSPHO_VAL),
             ("  MISSING: " + " ".join(missing)) if missing else ""))
    print("null-channel records (hard-linked, must be identical): %d"
          % len(null))

    # ---- 1. the null channel -----------------------------------------------
    print("\nNULL CHANNEL. These %d records are byte-identical npz across the "
          "three arms." % len(null))
    print("Any difference here is run-to-run nondeterminism, and it is the "
          "scale against")
    print("which the %d phospho differences below have to be read.\n" % len(phos))
    print("  %-14s %10s %10s %10s" % ("metric", "max |off-trt|",
                                      "max |off-sham|", "n nonzero"))
    nullscale = {}
    for key in KEYS:
        dts, dss, nz = [], [], 0
        for r in null:
            a_, b_, c_ = (med(arms["off"][r], key), med(arms["treatment"][r], key),
                          med(arms["sham"][r], key))
            if a_ is None or b_ is None or c_ is None:
                continue
            dts.append(abs(a_ - b_))
            dss.append(abs(a_ - c_))
            if a_ != b_ or a_ != c_:
                nz += 1
        if dts:
            nullscale[key] = max(max(dts), max(dss))
            print("  %-14s %10.4f %10.4f %10d"
                  % (key, max(dts), max(dss), nz))
    if nullscale and max(nullscale.values()) == 0.0:
        print("\n  -> bit-identical on the null channel. The run is "
              "deterministic, so any")
        print("     nonzero phospho difference is caused by the retyping and "
              "nothing else.")
    else:
        print("\n  -> NOT deterministic. A phospho difference smaller than the "
              "figures above")
        print("     is not attributable to the retyping.")

    # ---- 2. the phospho records -------------------------------------------
    print("\nPHOSPHORYLATED RECORDS, median over the %d diffusion samples. "
          "Lower is better."
          % len(arms["off"][phos[0]].get("pep_rmsd", [])) if phos else "")
    for key in KEYS:
        print("\n  %s" % key)
        print("    %-6s %9s %9s %9s %11s %11s"
              % ("record", "off", "treat", "sham",
                 "trt-sham", "off-trt"))
        acc = defaultdict(list)
        for r in phos:
            vs = {arm: med(arms[arm][r], key) for arm in ARMS}
            if any(v is None for v in vs.values()):
                print("    %-6s (missing)" % r)
                continue
            ts = vs["treatment"] - vs["sham"]
            ot = vs["off"] - vs["treatment"]
            acc["trt_sham"].append(ts)
            acc["off_trt"].append(ot)
            print("    %-6s %9.4f %9.4f %9.4f %+11.4f %+11.4f"
                  % (r, vs["off"], vs["treatment"], vs["sham"], ts, ot))
        if acc["trt_sham"]:
            n = len(acc["trt_sham"])
            print("    %-6s %9s %9s %9s %+11.4f %+11.4f   <- median"
                  % ("", "", "", "", st.median(acc["trt_sham"]),
                     st.median(acc["off_trt"])))
            better = sum(1 for x in acc["trt_sham"] if x < 0)
            print("    treatment beats sham on %d of %d records "
                  "(negative trt-sham is better)" % (better, n))
            better = sum(1 for x in acc["off_trt"] if x > 0)
            print("    treatment beats off  on %d of %d records "
                  "(positive off-trt is better)" % (better, n))
            if key in nullscale:
                big = sum(1 for x in acc["trt_sham"]
                          if abs(x) > max(nullscale[key], 1e-9))
                print("    %d of %d exceed the null-channel scale of %.4f"
                      % (big, n, nullscale[key]))

    # ---- 3. the aggregate the config itself reports ------------------------
    print("\nWHOLE-SET lDDT from each arm's val_state (all 99 records, so the "
          "7 phospho")
    print("records are 7%% of it -- a change there is diluted ~14x):")
    for arm in ARMS:
        f = sorted((root / f"{a.prefix}{arm}").glob(
            "val_state_epoch*_step*.json"))
        if not f:
            print("  %-10s (no per-epoch val_state)" % arm)
            continue
        m = json.loads(f[0].read_text()).get("metrics", {})
        print("  %-10s lddt.protein_protein %.4f   lddt.intra_protein %.4f"
              % (arm,
                 m.get("lddt.protein_protein", {}).get("mean_value", float("nan")),
                 m.get("lddt.intra_protein", {}).get("mean_value", float("nan"))))

    print("\nREAD THE n. This is 7 paired records. The test split contains no "
          "phospho")
    print("record, so it cannot be used, and 92 of the 99 are hard-linked "
          "controls.")
    print("sham -> treatment is the clean contrast; off -> treatment conflates "
          "identity")
    print("with the tokenization-granularity change and cannot be attributed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
