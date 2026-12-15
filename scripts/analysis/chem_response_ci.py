#!/usr/bin/env python3
"""Bootstrap a confidence interval on the chemical-response ratio.

`protenix_score.py` prints ratio = median(cross) / median(within) and then
labels it from hard-coded cutoffs: < 1.2 "no chemical response", < 2.0
"marginal". A cutoff is not a test. On the AF3 MSA arm the three unmodified
yardstick records land at 0.96-0.98 and the two modified ones at 1.08 and 1.33,
and whether 1.33 means anything depends entirely on a spread that was never
computed.

So: resample the samples, not the distances. Each arm has n predictions drawn
from the same noise; the quantity of interest is a function of those draws, so
the bootstrap unit is the prediction index.

ONE CHOICE THAT MATTERS, MADE EXPLICIT. Resampling indices with replacement
produces repeated indices, and the distance between a prediction and itself is
exactly 0. Keeping those would drag the within-arm median toward zero and
inflate every ratio, which is the direction that would flatter the finding. Pairs
whose ORIGINAL indices coincide are therefore dropped, so the within-arm set is
always distances between genuinely different predictions.

The yardstick records are bootstrapped the same way and reported alongside. They
are the only honest reference: they carry no modification in either arm, so their
ratio is what this statistic does on pure sampler noise for THIS model, THIS
family and THIS sample count.
"""

from __future__ import annotations

import argparse
import itertools
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from protenix_score import collect, pred_ca, pred_vs_pred  # noqa: E402


def matrices(a: list, b: list):
    """Full distance matrices, computed once; the bootstrap only indexes them."""
    na, nb = len(a), len(b)
    waa = np.full((na, na), np.nan)
    for i, j in itertools.combinations(range(na), 2):
        waa[i, j] = waa[j, i] = pred_vs_pred(a[i], a[j])
    wbb = np.full((nb, nb), np.nan)
    for i, j in itertools.combinations(range(nb), 2):
        wbb[i, j] = wbb[j, i] = pred_vs_pred(b[i], b[j])
    cab = np.full((na, nb), np.nan)
    for i in range(na):
        for j in range(nb):
            cab[i, j] = pred_vs_pred(a[i], b[j])
    return waa, wbb, cab


def ratio_from(waa, wbb, cab, ia, ib):
    w = []
    for x, y in itertools.combinations(range(len(ia)), 2):
        if ia[x] != ia[y]:
            w.append(waa[ia[x], ia[y]])
    for x, y in itertools.combinations(range(len(ib)), 2):
        if ib[x] != ib[y]:
            w.append(wbb[ib[x], ib[y]])
    c = [cab[i, j] for i in ia for j in ib]
    if not w or not c:
        return np.nan
    mw = float(np.median(w))
    return float(np.median(c)) / mw if mw > 0 else np.nan


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--sample-dirs-only", action="store_true")
    ap.add_argument("--boot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    found = collect(Path(a.root), sample_dirs_only=a.sample_dirs_only)
    rng = np.random.default_rng(a.seed)

    print(f"\n chemical-response ratio with a {a.boot}-draw bootstrap over sample indices")
    print(f" {'family/record':<22} {'n':>7} {'ratio':>7} {'95% CI':>18}  note")
    for fam, jobs in sorted(found.items()):
        rids = sorted({k.rsplit("_", 1)[0] for k in jobs})
        for rid in rids:
            km, kn = f"{rid}_mod", f"{rid}_nomod"
            if km not in jobs or kn not in jobs:
                print(f" {fam}/{rid:<14} {'--':>7} {'--':>7} {'--':>18}  "
                      f"incomplete pair, skipped")
                continue
            try:
                A = [pred_ca(p) for p in jobs[km]]
                B = [pred_ca(p) for p in jobs[kn]]
            except ValueError as e:
                print(f" {fam}/{rid:<14}  !! {e}")
                continue
            if not A or not B:
                print(f" {fam}/{rid:<14} {f'{len(A)}/{len(B)}':>7} {'--':>7} "
                      f"{'--':>18}  empty arm, skipped")
                continue
            waa, wbb, cab = matrices(A, B)
            point = ratio_from(waa, wbb, cab,
                               list(range(len(A))), list(range(len(B))))
            draws = []
            for _ in range(a.boot):
                ia = rng.integers(0, len(A), len(A)).tolist()
                ib = rng.integers(0, len(B), len(B)).tolist()
                r = ratio_from(waa, wbb, cab, ia, ib)
                if not np.isnan(r):
                    draws.append(r)
            lo, hi = np.percentile(draws, [2.5, 97.5])
            print(f" {fam}/{rid:<14} {f'{len(A)}/{len(B)}':>7} {point:>7.3f} "
                  f"  [{lo:>6.3f}, {hi:>6.3f}]")
    print("\n Read the unmodified yardstick records' intervals first: they are what this"
          "\n statistic does on pure sampler noise at this sample count. A modified record"
          "\n whose interval overlaps theirs has not been shown to respond to the chemistry.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
