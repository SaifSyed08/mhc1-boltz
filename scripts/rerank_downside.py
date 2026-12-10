#!/usr/bin/env python3
"""How much can a reranker HURT? The downside half of the DeepRank question.

reports/RESULT_bestofn.md asked what a reranker could BUY and found a constant
~21-25% of existing error with no predictable winners. It did not ask what a
reranker could COST. Those are different questions and only the second one can
make things worse than doing nothing.

Framing. A ranker picks one sample out of the pool. With no ranker you take an
arbitrary sample, whose expected error is the pool MEAN. A perfect ranker gives
you the MIN. A perfectly perverse one gives you the MAX. So:

    upside   = mean - min      what the best possible ranker buys
    downside = max  - mean     what the worst possible ranker costs

A real ranker is somewhere in between, and a ranker that is merely uncorrelated
with quality sits at the mean, i.e. buys nothing and costs nothing. The risk is
a ranker that is ANTI-correlated with accuracy on some records -- which is
exactly what happens when a score rewards something that is not accuracy, for
example rewarding a compact, well-packed peptide when the truth is a bulged one.

If downside > upside the gamble is unfavourable: a scorer of unknown quality is
expected to hurt more than it helps.
"""
from __future__ import annotations
import json, pathlib, statistics as st, sys

RUNS = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "runs/eval_val99")
FIELD = "pep_rmsd"


def pool(tag: str) -> dict[str, list[float]]:
    out: dict[str, list[float]] = {}
    for d in sorted(RUNS.glob(f"{tag}_s*")):
        for f in sorted(d.glob("val_peptide_rank*.jsonl")):
            for line in f.read_text().splitlines():
                if not line.strip():
                    continue
                r = json.loads(line)
                if r.get("sanity") or r.get(FIELD) is None:
                    continue
                out.setdefault(r["record_id"], []).extend(
                    float(x) for x in r[FIELD])
    return out


def main() -> int:
    for tag in ("bon_pre", "bon_abrupt1"):
        p = pool(tag)
        if not p:
            continue
        rows = []
        for rid, vals in p.items():
            lo, hi, mu = min(vals), max(vals), st.fmean(vals)
            rows.append((rid, len(vals), lo, mu, hi, mu - lo, hi - mu))
        print("=" * 78)
        print(f" {tag}: what a reranker could buy vs what it could cost "
              f"({len(rows)} records, {FIELD})")
        print("=" * 78)
        up = [r[5] for r in rows]
        dn = [r[6] for r in rows]
        worse = [r for r in rows if r[6] > r[5]]
        print(f"  median upside   (mean - min) = {st.median(up):.3f} A")
        print(f"  median downside (max - mean) = {st.median(dn):.3f} A")
        print(f"  downside exceeds upside on   = {len(worse)} of {len(rows)} records")
        print(f"  worst single downside        = {max(dn):.3f} A")
        print(f"  mean downside / mean upside  = {st.fmean(dn)/st.fmean(up):.2f}x")

        rows.sort(key=lambda r: -r[6])
        print(f"\n  {'record':<8}{'n':>5}{'min':>8}{'mean':>8}{'max':>8}"
              f"{'upside':>8}{'downside':>10}")
        for r in rows[:10]:
            print(f"  {r[0]:<8}{r[1]:>5}{r[2]:>8.2f}{r[3]:>8.2f}{r[4]:>8.2f}"
                  f"{r[5]:>8.2f}{r[6]:>10.2f}")
        print("  ...")
        phos = [r for r in rows if r[0] in ("7ciq", "7cir", "7cis", "7dyn")]
        for r in sorted(phos, key=lambda r: r[0]):
            print(f"  {r[0]:<8}{r[1]:>5}{r[2]:>8.2f}{r[3]:>8.2f}{r[4]:>8.2f}"
                  f"{r[5]:>8.2f}{r[6]:>10.2f}")
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
