#!/usr/bin/env python3
"""At w = 0 the guided records must reproduce the unguided keyed baseline.

At w=0 the guidance step returns the unguided prediction, so a guided record's
first N samples should equal the baseline's first N samples for the same record.
Identity establishes two things at once:
  (a) guidance at w=0 is inert, and
  (b) sample k's noise does not depend on how many samples were drawn.
If they differ the cause is AMBIGUOUS between those two, and this says so rather
than guessing. Exits 1 on any difference.

    python3 -I scripts/check_pilot_inert.py <pilot_arm> <baseline_arm> id [id ...]
"""
import os
import sys

import numpy as np


def main() -> int:
    if len(sys.argv) < 4:
        print(__doc__)
        return 2
    pilot, base, ids = sys.argv[1], sys.argv[2], sys.argv[3:]
    same = diff = 0
    worst = 0.0
    for r in ids:
        fa = f"{pilot}/structures/{r}/coords.npz"
        fb = f"{base}/structures/{r}/coords.npz"
        if not (os.path.exists(fa) and os.path.exists(fb)):
            print(f"  {r}: missing ({'pilot' if not os.path.exists(fa) else 'baseline'})")
            diff += 1
            continue
        x = np.load(fa)["pred"]
        y = np.load(fb)["pred"][: x.shape[0]]
        if x.shape == y.shape and np.array_equal(x, y):
            same += 1
        else:
            diff += 1
            if x.shape == y.shape:
                worst = max(worst, float(np.abs(x - y).max()))
            print(f"  {r}: differs (shapes {x.shape} vs {y.shape})")
    print(f"identical to the baseline's first samples: {same}/{len(ids)}   "
          f"differing: {diff}   max |delta| {worst:.3f} A")
    if diff:
        print("NOT INERT. Either guidance at w=0 changes the result, or sample k's noise")
        print("depends on the sample count. Distinguish before trusting the pilot.")
        return 1
    print("OK: w=0 is inert and noise is independent of the sample count.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
