#!/usr/bin/env python3
"""Score the keyed-noise validation job. Prints its own definitions.

Two claims, each with an explicit pass criterion and an explicit failure mode:

  INERTNESS   runs/eval_val99/keyed_off  ==  runs/eval_val99/pb_off
              bit-for-bit on `pred`, over all 21 records. Establishes that
              declaring the fifth patch state changes nothing for any job that
              does not set BOLTZ_KEYED_NOISE. If this fails, every arm run from
              this checkout is suspect, not just the keyed ones.

  DETERMINISM runs/eval_val99/keyed_on_r1 == runs/eval_val99/keyed_on_r2
              bit-for-bit on `pred`, over all 21 records. Establishes that the
              keyed field is reproducible through the real sampler across 21
              consecutive sample() calls -- which is the check for the cache bug
              that would have given every record after the first the atom keys
              of record 1.

  (A third quantity is REPORTED, not asserted: keyed_on vs keyed_off, which
  SHOULD differ. They sample different noise fields, both valid. Reporting it
  guards the opposite failure -- a gate that silently never turned on would make
  both claims above pass trivially, and that is exactly the vacuous self-check
  this repo has shipped twice.)

Usage:  python3 -I scripts/score_keyed_validate.py [--root runs/eval_val99]
"""

from __future__ import annotations

import argparse
import hashlib
import os
import sys

import numpy as np

ARMS = ("pb_off", "keyed_off", "keyed_on_r1", "keyed_on_r2")


def load_pred(root: str, arm: str, rid: str):
    p = os.path.join(root, arm, "structures", rid, "coords.npz")
    if not os.path.exists(p):
        return None
    d = np.load(p)
    if "pred" not in d:
        return None
    return np.asarray(d["pred"])


def digest(a: np.ndarray) -> str:
    return hashlib.md5(np.ascontiguousarray(a, dtype=np.float32).tobytes()).hexdigest()[:12]


def records(root: str, arm: str) -> list[str]:
    d = os.path.join(root, arm, "structures")
    return sorted(os.listdir(d)) if os.path.isdir(d) else []


def compare(root: str, a: str, b: str, rids: list[str]):
    """Return (n_compared, n_identical, max_abs_delta, per-record notes)."""
    n = ident = 0
    worst = 0.0
    notes = []
    for rid in rids:
        xa, xb = load_pred(root, a, rid), load_pred(root, b, rid)
        if xa is None or xb is None:
            notes.append(f"    {rid}: MISSING in {a if xa is None else b}")
            continue
        if xa.shape != xb.shape:
            notes.append(f"    {rid}: shape {xa.shape} vs {xb.shape}")
            n += 1
            worst = float("inf")
            continue
        n += 1
        same = digest(xa) == digest(xb)
        ident += int(same)
        d = float(np.abs(xa.astype(np.float64) - xb.astype(np.float64)).max())
        worst = max(worst, d)
        if not same:
            notes.append(f"    {rid}: differs, max |delta| {d:.6f} A")
    return n, ident, worst, notes


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    args = ap.parse_args()
    root = args.root

    print("=" * 74)
    print("keyed-noise validation")
    print("  quantity compared : the `pred` array of structures/<rid>/coords.npz")
    print("  statistic         : md5 of the float32 bytes, plus max |delta| in A")
    print("  pass criterion    : byte-identical on every record present in both")
    print("=" * 74)
    for arm in ARMS:
        print(f"  {arm:<14} {len(records(root, arm)):>3} record dirs")
    print()

    rc = 0

    # ---- INERTNESS ----------------------------------------------------------
    base = sorted(set(records(root, "pb_off")) & set(records(root, "keyed_off")))
    print(f"[1] INERTNESS  keyed_off vs pb_off  ({len(base)} shared records)")
    if not base:
        print("    !! no shared records -- cannot establish inertness. FAIL")
        rc = 1
    else:
        n, ident, worst, notes = compare(root, "pb_off", "keyed_off", base)
        print(f"    identical on {ident}/{n}, max |delta| {worst:.6f} A")
        for ln in notes[:10]:
            print(ln)
        if ident == n and n > 0:
            print("    PASS -- the patch state is inert with the gate off")
        else:
            print("    FAIL -- the state is NOT inert; other arms from this")
            print("            checkout are affected, not only keyed ones")
            rc = 1
    print()

    # ---- DETERMINISM --------------------------------------------------------
    pair = sorted(set(records(root, "keyed_on_r1")) & set(records(root, "keyed_on_r2")))
    print(f"[2] DETERMINISM  keyed_on_r1 vs keyed_on_r2  ({len(pair)} shared records)")
    if not pair:
        print("    !! no shared records -- cannot establish determinism. FAIL")
        rc = 1
    else:
        n, ident, worst, notes = compare(root, "keyed_on_r1", "keyed_on_r2", pair)
        print(f"    identical on {ident}/{n}, max |delta| {worst:.6f} A")
        for ln in notes[:10]:
            print(ln)
        if ident == n and n > 0:
            print("    PASS -- keyed sampling is reproducible across 21 records")
        else:
            print("    FAIL -- not reproducible. Suspect the per-call key reset")
            print("            (a stale cache gives later records record 1's keys)")
            rc = 1
    print()

    # ---- THE GATE ACTUALLY TURNED ON (reported, and required to be nonzero) --
    both = sorted(set(records(root, "keyed_off")) & set(records(root, "keyed_on_r1")))
    print(f"[3] GATE CHECK  keyed_on_r1 vs keyed_off  ({len(both)} shared records)")
    print("    These SHOULD differ: a different noise field, equally valid.")
    if both:
        n, ident, worst, _ = compare(root, "keyed_off", "keyed_on_r1", both)
        print(f"    identical on {ident}/{n}, max |delta| {worst:.6f} A")
        if ident == n:
            print("    FAIL -- the two arms are identical, so BOLTZ_KEYED_NOISE=1")
            print("            did nothing and claims [1] and [2] above are vacuous:")
            print("            they would pass for a patch that was never reached.")
            rc = 1
        else:
            print("    PASS -- the gate is live, so [1] and [2] are not vacuous")
    else:
        print("    !! cannot check whether the gate turned on. FAIL")
        rc = 1

    print()
    print("=" * 74)
    print("VERDICT: " + ("all checks pass" if rc == 0 else "FAILED -- see above"))
    print("=" * 74)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
