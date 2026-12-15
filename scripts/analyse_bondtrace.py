#!/usr/bin/env python3
"""Where in the diffusion does the projection do its work, and on which atoms?

Reads the [bondtrace] lines written by src/bond_projection.py with BOLTZ_BOND_TRACE=1 and reports,
per sigma band and atom class:

  corr        mean correction applied by the projection, A per atom
  /step       the same, divided by the model's own denoising step at that sigma -- the fraction of
              the step the projection is overriding. Near 1 means the projection, not the model,
              is deciding where the atom goes; near 0 means it is trimming.
  /w0         the same, divided by the UNGUIDED arm's correction in the same sigma band -- how much
              of the correction exists only because guidance was applied.

Sigma bands are geometric, because the sampler's schedule is. A band with no step in some arm is
printed as '.', never silently dropped.

    python3 scripts/analyse_bondtrace.py <log> [<log> ...]
"""
import re
import sys
from collections import defaultdict

import numpy as np

CLASSES = ("receptor", "pep_backbone", "pep_sidechain", "phosphate")
EDGES = np.array([0.0, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, np.inf])


def parse(paths):
    rows = defaultdict(list)          # arm -> list of (sigma, step, {cls: (mean, max)})
    arm = "?"
    pat = re.compile(r"^\[bondtrace\] sigma=(\S+) denoise_step=(\S+) corr_mean/max_per_class (.*)$")
    for p in paths:
        with open(p) as fh:
            for line in fh:
                m = re.match(r"^######## arm=(\S+)", line)
                if m:
                    arm = m.group(1)
                    continue
                m = pat.match(line)
                if not m:
                    continue
                per = {}
                for tok in m.group(3).split():
                    k, _, v = tok.partition("=")
                    if v == "." or "/" not in v:
                        continue
                    a, b = v.split("/")
                    per[k] = (float(a), float(b))
                rows[arm].append((float(m.group(1)), float(m.group(2)), per))
    return rows


def band_table(rows, arm, base=None):
    out = {}
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        sel = [r for r in rows.get(arm, []) if lo <= r[0] < hi]
        if not sel:
            continue
        step = np.nanmean([r[1] for r in sel])
        per = {}
        for c in CLASSES:
            v = [r[2][c][0] for r in sel if c in r[2]]
            mx = [r[2][c][1] for r in sel if c in r[2]]
            if v:
                per[c] = (float(np.mean(v)), float(np.max(mx)))
        out[(lo, hi)] = (len(sel), step, per)
    return out


def main():
    rows = parse(sys.argv[1:])
    if not rows:
        print("no [bondtrace] lines found")
        return 1
    arms = sorted(rows)
    # THE BASELINE IS NAMED, NOT GUESSED. This took the first w0 arm in alphabetical order
    # and never said which one it had taken, so with several w0 arms present every delta in
    # the table below was measured against an arm chosen by its name. --base picks one
    # explicitly; otherwise the choice and the alternatives are both printed.
    w0s = [a for a in arms if a.endswith("w0")]
    if "--base" in sys.argv:
        base = sys.argv[sys.argv.index("--base") + 1]
        if base not in rows:
            print(f"!! --base {base} is not among the arms traced: {', '.join(arms)}")
            return 1
    else:
        base = w0s[0] if w0s else None
    if base is None:
        print("!! no w=0 arm among " + ", ".join(arms) +
              "; the per-band deltas below have NO baseline and are absolute values.")
    else:
        print(f"baseline: {base}" +
              (f"   !! chosen as the first of {len(w0s)} w=0 arms ({', '.join(w0s)}); "
               f"pass --base to choose" if len(w0s) > 1 and "--base" not in sys.argv else ""))
    btab = band_table(rows, base) if base else {}
    for arm in arms:
        tab = band_table(rows, arm)
        print(f"\n=== {arm}   ({len(rows[arm])} projected steps traced)")
        print(f"{'sigma band':>14}{'steps':>7}{'denoise step':>14}" +
              "".join(f"{c:>26}" for c in CLASSES))
        print(f"{'':>14}{'':>7}{'A/atom':>14}" + "".join(f"{'corr  /step   /w0':>26}" for _ in CLASSES))
        for k in sorted(tab, key=lambda t: -t[0]):
            n, step, per = tab[k]
            lo, hi = k
            line = f"{lo:>6.3g}-{hi:<7.3g}{n:>7}{step:>14.3g}"
            for c in CLASSES:
                if c not in per:
                    line += f"{'.':>26}"
                    continue
                m, _mx = per[c]
                rel = m / step if step and np.isfinite(step) and step > 0 else float("nan")
                b = btab.get(k, (0, 0, {}))[2].get(c, (float("nan"),))[0]
                r0 = m / b if b and np.isfinite(b) and b > 0 else float("nan")
                line += f"{m:>10.4f}{rel:>8.2f}{r0:>8.1f}"
            print(line)
    if base:
        print(f"\n/w0 is relative to {base}. A value of 1.0 means guidance added no correction in "
              "that band; 10 means the projection is undoing ten times as much as it does unguided.")
    # the question the run exists to answer
    print("\nCONCENTRATION: share of the TOTAL correction (sum over traced steps, peptide atoms) "
          "that falls above sigma 3, i.e. where coordinates are still mostly noise:")
    for arm in arms:
        tot = hi_ = 0.0
        for s, _st, per in rows[arm]:
            v = sum(per[c][0] for c in ("pep_backbone", "pep_sidechain", "phosphate") if c in per)
            tot += v
            if s > 3.0:
                hi_ += v
        print(f"  {arm:<12} {hi_ / tot:.0%} above sigma 3" if tot else f"  {arm:<12} no correction")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
