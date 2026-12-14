#!/usr/bin/env python3
"""Per-state accuracy: how far is each sample's peptide from ITS OWN crystal?

WHY SEPARATELY FROM THE CONTRAST. score_state_contrast measures the DIFFERENCE between the two
states and how much of the crystal difference it recovers. A method can raise that number while
making both structures worse -- the difference is a projection onto one direction, and nothing in
it rewards being close to either deposit. This reports the plain accuracy instead, per record:

  groove RMSD   the alpha1/alpha2 CA fit used to build the frame (how well the groove is placed)
  pepCA RMSD    peptide CA RMSD to that record's own crystal, after superposing on ITS OWN groove
                (so it is the peptide's error given a correctly placed groove, not a whole-complex
                number dominated by the receptor)
  (all-atom     NOT COMPUTED. This line previously promised an all-atom RMSD over
                every peptide heavy atom resolved in both members. No such column is
                printed and no such quantity is computed anywhere in this file: the
                output is CA-only throughout. Audit blocker 15, 2026-12-14. Read
                `pepCA RMSD` as what it says, and do not cite this script for an
                all-atom number.)

Superposition uses the record's own groove, never its peptide, so the peptide RMSD cannot be
flattered by fitting the thing being measured. No crystal information enters the prediction --
the crystal is only the yardstick here.

    python3 scripts/score_state_rmsd.py <arm_dir> [--ids file] [--arm-a dir]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from score_phosbench import GROOVE, Rec, kabsch, rmsd  # noqa: E402
from score_state_contrast import PAIRS, peptide_map  # noqa: E402


def per_record(rid, arm):
    r = Rec(rid, arm)
    ok, msg = r.order_ok()
    if not ok:
        raise ValueError(f"{rid}: atom order unverified ({msg})")
    g = r.groove_map()
    if len(g) < 100:
        raise ValueError(f"{rid}: only {len(g)} groove CA")
    G = np.array([g[k] for k in sorted(g)])
    p = peptide_map(r)
    P = np.array([p[k] for k in sorted(p)])
    out = []
    for k in range(len(r.pred)):
        x = r.pred[k]
        if not np.isfinite(x).all():
            out.append((np.nan, np.nan))
            continue
        T = kabsch(x[G], r.true[G])                 # fit on the groove only
        out.append((rmsd(T(x[G]), r.true[G]), rmsd(T(x[P]), r.true[P])))
    return np.array(out, dtype=float), len(P)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("arm")
    ap.add_argument("--ids")
    ap.add_argument("--arm-a", default=None, help="run dir for the unmodified member of each pair")
    args = ap.parse_args()
    ids = None
    if args.ids:
        ids = [x.strip().lower() for x in Path(args.ids).read_text().split() if x.strip()]

    print(f"{'record':<8}{'role':<6}{'n':>4}{'groove RMSD':>13}{'pepCA RMSD':>12}{'SE':>7}{'best':>7}{'worst':>7}")
    seen = set()
    for a, b in PAIRS:
        for rid, role in ((a, "A"), (b, "B")):
            if rid in seen or (ids is not None and rid not in ids):
                continue
            seen.add(rid)
            arm = (args.arm_a or args.arm) if role == "A" else args.arm
            try:
                v, npos = per_record(rid, arm)
            except Exception as exc:                 # a record that cannot be read is SAID so
                print(f"{rid:<8}{role:<6}{'--':>4}  unreadable: {exc}")
                continue
            ok = np.isfinite(v[:, 1])
            if not ok.any():
                print(f"{rid:<8}{role:<6}{0:>4}  every sample non-finite")
                continue
            pep = v[ok, 1]
            print(f"{rid:<8}{role:<6}{int(ok.sum()):>4}{np.mean(v[ok, 0]):>13.3f}"
                  f"{pep.mean():>12.3f}{pep.std(ddof=1) / np.sqrt(len(pep)):>7.3f}"
                  f"{pep.min():>7.3f}{pep.max():>7.3f}")
    print("\nSuperposition is on the groove CA only; the peptide is never fitted to itself.")


if __name__ == "__main__":
    main()
