#!/usr/bin/env python3
"""Best-of-N curve from the seed sweep that scripts/ls6_bestofn.slurm produces.

THE QUESTION. Is the correct peptide conformer ever drawn by the diffusion
sampler? reports/RESULT_reranker_ceiling.md answered a much narrower question --
"what would a perfect reranker buy over the THREE samples that exist" -- and got
0.167 A. That is not an answer about sampling depth, and it has been read as
though it were. This script reads a pooled 100-sample draw per record and
reports what best-of-K buys as K grows.

HOW E[best-of-K] IS ESTIMATED, and why not just min(first K).
Taking the first K of the pool gives ONE realisation of best-of-K, which at
K=50 out of 100 is almost the pool minimum and at K=3 is pure luck. Instead
each K is estimated by resampling K of the N pooled samples WITHOUT replacement,
many times, and averaging the minimum. That is the unbiased estimate of
E[min over K draws] under the sampler's own distribution, and it is monotone
non-increasing in K by construction, so a non-monotone column means a bug, not
a finding.

WHAT MAKES THE ANSWER POSITIVE OR NEGATIVE.
  positive (scoring is the problem): E[best-of-100] sits well below
      E[best-of-3], and below the deposited floor is not required -- only that
      the gain is large next to the 0.35 A the model currently sits above the
      floor (reports/RESULT_deposited_floor.md).
  negative (sampling is the problem): the curve flattens by K=10-20 and
      best-of-100 is within noise of best-of-3. Then no rescorer can help and
      the oracle ceiling at N=3 was not an artefact after all.

A GUARD THIS SCRIPT ENFORCES, because the project got it wrong once already
(reports/RESULT_deposited_floor.md section 5): every comparison printed here is
mean-against-mean or median-against-median over the SAME record set, named in
the header of each table. Mixing a mean with a median, or comparing across two
record sets, is how a 0.655-vs-0.656 "the model is already at the floor" claim
survived a day.

Usage:
    python3 scripts/bestofn_curve.py bon_pre [bon_abrupt1 ...]
    python3 scripts/bestofn_curve.py --runs runs/eval_val99 --field pep_rmsd bon_pre
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

import numpy as np

# Records the project reasons about by name. Printed per-record as well as in
# the aggregate, because the aggregate over 99 hides exactly the records the
# phosphorylation question lives in.
PHOSPHO = ["7ciq", "7cir", "7cis", "7dyn"]
EPR = ["7rzc", "7rzd", "7s79", "7s8f", "7s8g", "7s8h", "7s8n"]

KS = [1, 2, 3, 5, 10, 20, 50, 100]


def load_pool(run_dir: Path, field: str) -> dict[str, list[float]]:
    """record_id -> every per-sample value across every rank file in run_dir.

    Ranks never share a file (src/peptide_rmsd.py), so reading all of
    val_peptide_rank*.jsonl and keying by record_id reassembles the full set
    without double counting. A record validated more than once in a directory
    would double count, which is why ls6_eval_val99.slurm rm -rf's a
    half-finished attempt instead of appending to it.
    """
    pool: dict[str, list[float]] = defaultdict(list)
    files = sorted(run_dir.glob("val_peptide_rank*.jsonl"))
    if not files:
        return {}
    for fp in files:
        for line in fp.read_text().splitlines():
            if not line.strip():
                continue
            row = json.loads(line)
            if row.get("sanity"):
                continue  # sanity-check pass, not a measurement
            vals = row.get(field)
            if vals is None:
                continue
            if not isinstance(vals, list):
                vals = [vals]
            pool[row["record_id"]].extend(float(v) for v in vals)
    return dict(pool)


def expected_best_of_k(vals: np.ndarray, k: int, draws: int, rng) -> float:
    """E[min of k samples drawn without replacement from vals].

    Exact for k == 1 (the mean) and k == len(vals) (the min); Monte-Carlo in
    between. Without replacement because the pool IS the sample -- drawing with
    replacement would model a larger population than we measured and bias the
    minimum upward at large k.
    """
    n = len(vals)
    if k <= 1:
        return float(vals.mean())
    if k >= n:
        return float(vals.min())
    idx = rng.random((draws, n)).argsort(axis=1)[:, :k]
    return float(vals[idx].min(axis=1).mean())


def curve_for_pool(pool: dict[str, list[float]], ks: list[int], draws: int,
                   seed: int = 20261208) -> tuple[dict[str, dict[int, float]], int]:
    rng = np.random.default_rng(seed)
    per_record: dict[str, dict[int, float]] = {}
    n_min = min(len(v) for v in pool.values()) if pool else 0
    for rid, vals in sorted(pool.items()):
        a = np.asarray(vals, dtype=float)
        per_record[rid] = {k: expected_best_of_k(a, k, draws, rng) for k in ks}
    return per_record, n_min


def fmt_row(label: str, cells: list[str], w: int = 9) -> str:
    return f"| {label:<22} | " + " | ".join(f"{c:>{w}}" for c in cells) + " |"


def report(name: str, per_record: dict[str, dict[int, float]], ks: list[int],
           n_pool: int, n_min: int) -> None:
    rids = sorted(per_record)
    print()
    print("=" * 78)
    print(f" {name}: expected best-of-K peptide CA RMSD (A)")
    print(f" {len(rids)} records, {n_pool} pooled samples each"
          + (f" (smallest pool {n_min})" if n_min != n_pool else ""))
    print("=" * 78)
    head = fmt_row("K", [str(k) for k in ks])
    print(head)
    print("|" + "-" * (len(head) - 2) + "|")

    # Aggregates over ALL records in this pool. Both mean and median are
    # printed, and nothing below ever compares one against the other.
    for agg_name, agg in (("mean over records", statistics.fmean),
                          ("median over records", statistics.median)):
        cells = [f"{agg([per_record[r][k] for r in rids]):.3f}" for k in ks]
        print(fmt_row(agg_name, cells))

    # The gain is what decides sampling vs scoring, so state it explicitly
    # rather than leaving it to be subtracted by eye.
    print("|" + "-" * (len(head) - 2) + "|")
    k_lo, k_hi = 3, max(ks)
    for agg_name, agg in (("mean", statistics.fmean), ("median", statistics.median)):
        lo = agg([per_record[r][k_lo] for r in rids])
        hi = agg([per_record[r][k_hi] for r in rids])
        print(f"|   gain {k_lo} -> {k_hi} ({agg_name:<6}): {lo - hi:+.3f} A"
              f"   ({lo:.3f} -> {hi:.3f})".ljust(len(head) - 1) + "|")
    print("|" + "-" * (len(head) - 2) + "|")

    for group, members in (("phospho family", PHOSPHO), ("EPR family", EPR)):
        present = [m for m in members if m in per_record]
        if not present:
            continue
        print(fmt_row(f"-- {group} --", ["" for _ in ks]))
        for rid in present:
            print(fmt_row(rid, [f"{per_record[rid][k]:.3f}" for k in ks]))
    print()

    # Per-record gain distribution: the aggregate can hide a few records that
    # gain a lot, and those are exactly the ones a rescorer would target.
    gains = sorted(((per_record[r][3] - per_record[r][max(ks)], r) for r in rids),
                   reverse=True)
    print(f" records by gain from K=3 to K={max(ks)}:")
    for lo, hi, lbl in ((1.0, math.inf, "over 1.00 A"), (0.5, 1.0, "0.50 to 1.00 A"),
                        (0.25, 0.5, "0.25 to 0.50 A"), (0.10, 0.25, "0.10 to 0.25 A"),
                        (-math.inf, 0.10, "under 0.10 A")):
        n = sum(1 for g, _ in gains if lo <= g < hi)
        print(f"   {lbl:<16} {n:>3}")
    print(" largest gains:",
          ", ".join(f"{r} {g:+.2f}" for g, r in gains[:6]))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="+",
                    help="checkpoint tags as passed to ls6_bestofn.slurm, e.g. bon_pre")
    ap.add_argument("--runs", default="runs/eval_val99")
    ap.add_argument("--field", default="pep_rmsd",
                    help="pep_rmsd (CA by Boltz frame) or pep_rmsd_all "
                         "(CA by atom name, includes modified residues)")
    ap.add_argument("--draws", type=int, default=4000,
                    help="Monte-Carlo draws per (record, K)")
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()

    runs = Path(args.runs)
    out: dict[str, dict] = {}
    for name in args.names:
        seed_dirs = sorted(d for d in runs.glob(f"{name}_s*") if d.is_dir())
        if not seed_dirs:
            print(f"!! {name}: no seed directories matching {runs}/{name}_s*")
            continue
        merged: dict[str, list[float]] = defaultdict(list)
        used = []
        for d in seed_dirs:
            pool = load_pool(d, args.field)
            if not pool:
                print(f"   (skipping {d.name}: no rows)")
                continue
            used.append(d.name)
            for rid, vals in pool.items():
                merged[rid].extend(vals)
        if not merged:
            print(f"!! {name}: no usable rows")
            continue
        # Only keep records every seed contributed to, so the pool size is the
        # same for every record and K is comparable across the table.
        sizes = {rid: len(v) for rid, v in merged.items()}
        n_pool = max(sizes.values())
        dropped = [r for r, s in sizes.items() if s < n_pool]
        full = {r: v for r, v in merged.items() if sizes[r] == n_pool}
        ks = [k for k in KS if k <= n_pool]
        print(f"\n{name}: seeds {', '.join(used)}")
        if dropped:
            print(f"   dropped {len(dropped)} records with short pools: "
                  f"{', '.join(sorted(dropped)[:8])}"
                  + (" ..." if len(dropped) > 8 else ""))
        per_record, n_min = curve_for_pool(full, ks, args.draws)
        report(name, per_record, ks, n_pool, n_min)
        out[name] = {"field": args.field, "seeds": used, "n_pool": n_pool,
                     "ks": ks,
                     "per_record": {r: {str(k): v for k, v in d.items()}
                                    for r, d in per_record.items()}}

    if args.json_out and out:
        Path(args.json_out).write_text(json.dumps(out, indent=1))
        print(f"\nwrote {args.json_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
