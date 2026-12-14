#!/usr/bin/env python3
"""Turn the capacity test's trainlogs into the pre-registered table.

THE NUMBER THIS REPORTS IS A PROXY, AND SAYS SO IN ITS OWN HEADER. `ratio` here is computed
from a single denoised step at one fixed noise level, not from a sampled ensemble. The
primary endpoint in PLAN_finetune_track.md is the SAMPLED-ensemble ratio, which requires
running each arm's checkpoint through the normal prediction pipeline. The proxy is what
decides which arms are worth that cost; it is not the result.

THE NULL IS PRINTED IN THE SAME TABLE AS EVERYTHING ELSE. Required by the rule this project
earned when a specificity criterion turned out to be passed better by doing nothing
(RETRACTION_geometry_and_specificity_evidence.md): a criterion whose value under "change
nothing" is not shown cannot be read.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys


def load(d):
    p = os.path.join(d, "trainlog.json")
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="runs/captest")
    ap.add_argument("--window", type=int, default=20,
                    help="how many final steps to average for the end-state ratio")
    a = ap.parse_args()

    # Selftest runs write a trainlog.json too (one step, every gate), so globbing naively
    # would list them beside the real arms as one-step entries and the table would read as
    # though every arm had trained for one step.
    dirs = sorted(d for d in glob.glob(os.path.join(a.runs, "*"))
                  if os.path.isdir(d) and not os.path.basename(d).startswith("selftest"))
    skipped = sorted(os.path.basename(d) for d in glob.glob(os.path.join(a.runs, "selftest*"))
                     if os.path.isdir(d))
    if skipped:
        print(f"[skip] {len(skipped)} selftest run(s) excluded: {', '.join(skipped)}\n")
    rows = []
    for d in dirs:
        j = load(d)
        if j is None:
            print(f"[skip] {d}: no trainlog.json")
            continue
        log = j["log"]
        name = os.path.basename(d)
        if not log:
            rows.append(dict(arm=j["arm"], name=name, n=0, r0=None, r1=None,
                             c0=None, c1=None, loss0=None, loss1=None))
            continue
        w = min(a.window, len(log))
        r0 = log[0]["ratio"]; c0 = log[0]["cos"]
        r1 = sum(x["ratio"] for x in log[-w:]) / w
        c1 = sum(x["cos"] for x in log[-w:]) / w
        rows.append(dict(arm=j["arm"], name=name, n=len(log), r0=r0, r1=r1, c0=c0, c1=c1,
                         loss0=log[0]["loss"], loss1=sum(x["loss"] for x in log[-w:]) / w))

    if not rows:
        print("!! no arms found; nothing to report")
        return 1

    print("CAPACITY TEST -- PROXY RATIO FROM A SINGLE DENOISED STEP, NOT A SAMPLED ENSEMBLE")
    print(f"end-state values are means over the last {a.window} steps\n")
    # Widths must match the data rows below exactly. A header that is one character narrow
    # runs two labels together ("ratio_0ratio_end") and invites reading the wrong column --
    # which is how `proj` got compared against a bar meant for `recovered` earlier today.
    print("%-10s%-34s%6s%10s%10s%9s%9s%11s%11s" %
          ("arm", "run", "steps", "ratio_0", "ratio_end", "cos_0", "cos_end",
           "loss_0", "loss_end"))
    zs = next((r for r in rows if r["arm"] == "zeroshot"), None)
    for r in rows:
        f = lambda v, p=3: ("%.*f" % (p, v)) if v is not None else "--"
        print("%-10s%-34s%6d%10s%10s%9s%9s%11s%11s" %
              (r["arm"], r["name"], r["n"], f(r["r0"]), f(r["r1"]), f(r["c0"]), f(r["c1"]),
               f(r["loss0"], 4), f(r["loss1"], 4)))

    print("\nREADING, against the pre-registration in PLAN_finetune_track.md section B:")
    tr = {r["arm"]: r for r in rows}
    def moved(arm):
        r = tr.get(arm)
        return None if (r is None or r["r1"] is None or r["r0"] is None) else r["r1"] - r["r0"]
    m_ord, m_diff, m_both, m_sham = (moved(k) for k in ("ordinary", "diff", "both", "sham"))
    print(f"  ratio moved by:  ordinary {m_ord if m_ord is None else round(m_ord,3)}  "
          f"diff {m_diff if m_diff is None else round(m_diff,3)}  "
          f"both {m_both if m_both is None else round(m_both,3)}  "
          f"sham {m_sham if m_sham is None else round(m_sham,3)}")
    if m_ord is not None and m_diff is not None:
        if abs(m_ord) >= abs(m_diff) * 0.8:
            print("  -> ORDINARY FINE-TUNING MOVES IT AS FAR. On the pre-registration this "
                  "means the\n     differential loss is unnecessary machinery and the "
                  "differential was never the\n     bottleneck. Report that, do not tune "
                  "around it.")
        else:
            print("  -> the paired loss moves it further than plain structure loss.")
    if m_sham is not None and m_diff is not None and abs(m_sham) >= abs(m_diff) * 0.8:
        print("  -> SHAM MATCHES DIFF: the gain is from spending gradient steps on these "
              "coordinates,\n     not from the paired supervision. This is the arm that "
              "catches that, and it fired.")
    if zs is not None:
        print(f"  null (zeroshot, no training): ratio_0 = "
              f"{zs['r0'] if zs['r0'] is not None else '--'}; the zeroshot arm takes no "
              f"steps by design, so its end-state is its start-state.")
    print("\nNEXT, if and only if an arm moved the proxy: run that arm's checkpoint through "
          "the\nnormal sampling pipeline and score the ENSEMBLE ratio. The proxy decides what "
          "is worth\nevaluating; it is not the endpoint.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
