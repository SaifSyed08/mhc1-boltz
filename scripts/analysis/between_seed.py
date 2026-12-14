#!/usr/bin/env python3
"""Per-seed values and the BETWEEN-SEED spread, which is the uncertainty that matters.

Audit blocker 11. score_state_contrast.py prints SD(proj)/sqrt(n) across the 50 diffusion
samples of one arm. Those 50 samples share a checkpoint, a record, a seed and a noise
schedule, so that se estimates how far THIS arm's ensemble wanders -- the Monte-Carlo error
of its own mean -- and not how much the answer would move if the experiment were rerun. For
any claim of the form "guidance recovers X% of the displacement", the seed is the unit, and
the between-seed spread is 4-6x the printed se.

This script takes several arms that differ ONLY in seed and reports, per pair: each seed's
recovery, the mean, the between-seed SD, the between-seed SE, and the ratio of that SE to
the within-arm se the scorer printed. A claim survives only if it survives the right column.
"""
from __future__ import annotations

import argparse
import math
import os
import sys

sys.path.insert(0, "scripts")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "scripts"))
import score_state_contrast as S  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("arms", nargs="+", help="arm directories differing only in seed")
    ap.add_argument("--metric", choices=("proj", "recovered"), default="proj",
                    help="which column to spread. `proj` is the mean projection in A, "
                         "`recovered` is proj/rms_xtal. A pass bar belongs to ONE of them; "
                         "applying a proj bar to a recovery number silently compares "
                         "different quantities, which is a mistake already made once.")
    ap.add_argument("--bar", type=float, default=None,
                    help="optional pass bar on recovery, applied per seed AND to the mean")
    a = ap.parse_args()

    per = {}        # (pa, pb) -> list of (arm, recovered, printed_se_on_recovery)
    for arm in a.arms:
        for pa, pb in [p[:2] for p in S.PAIRS]:
            try:
                r = S.score_pair(arm, pa, pb)
            except Exception:
                continue
            if not getattr(r, "ok", False):
                continue
            scale = r.rms_xtal if a.metric == "recovered" else 1.0
            rec = float(r.proj.mean()) / scale
            n = len(r.proj)
            se_within = (float(r.proj.std(ddof=1)) / math.sqrt(n)) / scale if n > 1 else float("nan")
            per.setdefault((pa, pb), []).append((os.path.basename(arm), rec, se_within))

    if not per:
        print("!! no pair scored in any of the given arms")
        return 1

    print(f"BETWEEN-SEED SPREAD OF `{a.metric}`  (the seed is the inferential unit)")
    print("%-13s%6s%34s%9s%9s%9s%9s" %
          ("pair", "seeds", "per-seed recovery", "mean", "SD", "SE", "SE/se_w"))
    rc = 0
    for (pa, pb), rows in sorted(per.items()):
        vals = [r[1] for r in rows]
        k = len(vals)
        mean = sum(vals) / k
        if k > 1:
            sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / (k - 1))
            se = sd / math.sqrt(k)
        else:
            sd = se = float("nan")
        se_w = sum(r[2] for r in rows) / k
        ratio = se / se_w if se_w and se_w == se_w and se_w > 0 else float("nan")
        shown = " ".join(f"{v:+.3f}" for v in vals)
        print("%-13s%6d%34s%9.3f%9.3f%9.3f%9.1f" %
              (f"{pa}/{pb}", k, shown[:34], mean, sd, se, ratio))
        if k < 2:
            print(f"               !! only one seed: no between-seed spread is estimable, "
                  f"and the printed se does not stand in for it")
            rc = 1
        if a.bar is not None and k > 1:
            n_pass = sum(1 for v in vals if v >= a.bar)
            verdict = ("ALL seeds pass" if n_pass == k else
                       f"{n_pass}/{k} seeds pass" if n_pass else "NO seed passes")
            mean_pass = "mean passes" if mean >= a.bar else "MEAN FAILS"
            flag = "" if n_pass == k and mean >= a.bar else "   <-- not replicated"
            print(f"               bar {a.bar:.3f}: {verdict}; {mean_pass}; "
                  f"mean - 2*SE = {mean - 2 * se:+.3f}{flag}")

    print("\nSE/se_w is how much the scorer's printed se UNDERSTATES the uncertainty that")
    print("matters. Above ~2 the printed se should not appear in any claim at all.")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
