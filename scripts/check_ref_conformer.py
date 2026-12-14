#!/usr/bin/env python3
"""PRE-FLIGHT for the residue projection: is the reference conformer a sane target?

The projection holds every intra-residue 1-2 and 1-3 distance near the value in `ref_pos`, the
reference conformer Boltz is handed as an input feature. If that conformer's geometry were
systematically different from real geometry -- a phosphate drawn with the wrong P-O length, say --
the projection would enforce a WRONG chemistry while every band-based check reported success.
So before any arm runs, compare the reference distances against the deposited crystals:

  * atom-order agreement between the feature tensors and the coords.npz dumps (must be exact,
    or every index below refers to the wrong atom);
  * |crystal distance - reference distance| for every 1-2 and 1-3 pair in a peptide-chain residue.

FAILS (exit 1) when the median deviation exceeds half the band half-width, i.e. when the band is
centred far enough from real geometry that it would pull valid structures away from it. The
crystals are a YARDSTICK for the target's correctness, never a target themselves: nothing here
feeds a prediction.

    python3 scripts/check_ref_conformer.py <feats_dir> <arm_dir> <ids,comma> [tol12 tol13]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import bond_projection as bp  # noqa: E402
from score_phosbench import Rec  # noqa: E402


def main():
    feats_dir, arm, ids = sys.argv[1], sys.argv[2], sys.argv[3].split(",")
    tol12 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.10
    tol13 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.22
    import torch

    bad = 0
    print(f"{'record':<8}{'atoms':>7}{'name agree':>12}{'1-2 n':>7}{'med':>7}{'p95':>7}"
          f"{'1-3 n':>7}{'med':>7}{'p95':>7}")
    for rid in ids:
        f = torch.load(f"{feats_dir}/{rid}.pt", map_location="cpu", weights_only=False)
        f = f["feats"] if isinstance(f, dict) and "feats" in f else f
        tok = f["atom_to_token"][0].numpy().argmax(-1)
        asym = f["asym_id"][0].numpy().astype(np.int64)[tok]
        resi = f["residue_index"][0].numpy().astype(np.int64)[tok]
        ch = f["ref_atom_name_chars"][0].numpy()
        ch = ch.argmax(-1) if ch.ndim == 3 else ch
        names = np.array(bp.decode_names(ch), dtype=object)
        real = f["atom_pad_mask"][0].numpy().astype(bool).ravel()
        ref = f["ref_pos"][0].numpy()
        uid = f["ref_space_uid"][0].numpy().ravel()

        r = Rec(rid, arm)
        ok, msg = r.order_ok()
        if not ok:
            print(f"{rid:<8}  atom order unverified: {msg}")
            bad += 1
            continue
        keep = r.remap >= 0
        dpos = r.remap[keep]
        agree = float((np.array(r.an, dtype=object)[keep] == names[dpos]).mean())
        X = np.full((len(names), 3), np.nan)
        X[dpos] = np.asarray(r.src_xyz)[keep]

        ii, jj, lo, hi, is13 = bp.build_residue_pairs(
            ref, uid, asym, resi, real, tol12=tol12, tol13=tol13, context=rid)
        dref = 0.5 * (lo + hi)
        dx = np.linalg.norm(X[jj] - X[ii], axis=-1)
        good = np.isfinite(dx)
        dev = np.abs(dx - dref)
        row = []
        for m in (~is13 & good, is13 & good):
            v = dev[m]
            row.append((int(m.sum()), float(np.median(v)) if v.size else np.nan,
                        float(np.percentile(v, 95)) if v.size else np.nan))
        print(f"{rid:<8}{int(real.sum()):>7}{agree:>12.3f}" +
              "".join(f"{n:>7}{md:>7.3f}{p95:>7.3f}" for n, md, p95 in row))
        if agree < 0.999:
            print(f"  !! {rid}: feature and dump atom orders disagree; indices are not comparable")
            bad += 1
        for (n, md, _p95), tol, tag in zip(row, (tol12, tol13), ("1-2", "1-3")):
            if n == 0 or not np.isfinite(md):
                print(f"  !! {rid}: no comparable {tag} pair")
                bad += 1
            elif md > 0.5 * tol:
                print(f"  !! {rid}: median {tag} deviation {md:.3f} exceeds half the band "
                      f"half-width ({0.5 * tol:.3f}); the reference target is off-centre")
                bad += 1
    print("\nPASS: the reference conformer is a sane target" if not bad else
          f"\nFAIL: {bad} problem(s); do not run the residue projection on these records")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
