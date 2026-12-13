#!/usr/bin/env python3
"""Where is the peptide-bond defect, and is it at the modified residue?

WHY. Extending the chemical-validity gate to eval-path dumps showed that only
34 of 63 samples in `epr_pre_a` are chemically intact, and the violations
clustered at C4-N5 in the phosphorylated records -- the peptide bond immediately
after the phosphosite. That is worth localising rather than noting, for two
reasons:

  1. If a large fraction of samples are not molecules at the site of interest,
     then any conformational statistic computed over all samples is partly a
     statistic about broken geometry. This project has already retracted one
     headline for comparing broken structures against intact ones
     (RESULT_phosphorylation_breaks_the_backbone.md).

  2. It gives the atom-parent-typing fix a SECOND axis to be judged on, one that
     is independent of the conformational question. Upstream types every atom
     token of a modified residue `unk` (reports/RESULT_identity_xor_geometry.md).
     If the backbone distortion is specific to bonds touching a modified
     residue, that is evidence the missing identity damages local geometry, and
     a fix that supplies identity without collapsing tokens should repair it.
     A conformational effect and a chemistry effect pointing the same way is a
     much stronger result than either alone.

NOT the leaving-atom bug. That acts at parse time in `data/parse/schema.py`, and
the eval path never calls it: `data/module/training.py` loads the preprocessed
npz, which `scripts/retype_processed.py` documents as containing no OXT at all.
So `BOLTZ_DROP_LEAVING_ATOMS` cannot explain anything measured here.

THE CONTRAST, and its control
-----------------------------
Every peptide bond C(i)-N(i+1) in the peptide chain is classified:

  touching   residue i or i+1 is a modified residue (SEP/TPO/PTR/OSE/E7P)
  distant    neither is, in a record that HAS a modified residue
  control    neither is, in a record with NO modified residue at all

`distant` and `control` are two different nulls and both are needed. `touching`
vs `control` alone would confound "next to a modification" with "in a
phosphopeptide"; `touching` vs `distant` isolates locality WITHIN a record and so
is immune to any per-record difference in resolution, allele or crystal quality.

Bond length is set by chemistry, not conformation, so a deviation is a defect and
never a pose. Bounds are imported from the gate rather than restated, so there is
one definition.

Usage:
    python3 -I scripts/score_backbone_defect.py <arm_dir> [<arm_dir> ...]
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_chem_validity import CN_MAX, CN_MIN  # one definition, imported
from score_phosbench import Rec

MODIFIED = {"SEP", "TPO", "PTR", "OSE", "E7P"}


def peptide_chain_index(r: Rec):
    """The kept protein chain with 8-12 residues, by contact-free length rule."""
    best = None
    for ci, c in enumerate(r.ch):
        if not r.mask[ci] or int(c["mol_type"]) != 0:
            continue
        n = int(c["res_num"])
        if 8 <= n <= 12 and (best is None or n < best[0]):
            best = (n, ci)
    return None if best is None else best[1]


def bonds_of(r: Rec, k: int):
    """Yield (position_i, class, length) for every peptide bond in sample k."""
    ci = peptide_chain_index(r)
    if ci is None:
        return
    c = r.ch[ci]
    r0, rn = int(c["res_idx"]), int(c["res_num"])
    names = [r.rn[r0 + p] for p in range(rn)]
    has_mod = any(n in MODIFIED for n in names)
    xyz = r.pred[k]
    if not np.isfinite(xyz).all():
        raise ValueError(f"{r.pid}#{k}: non-finite coordinates")

    def atom(p, want):
        res = r.res[r0 + p]
        a0, an = int(res["atom_idx"]), int(res["atom_num"])
        for j in range(a0, a0 + an):
            if r.an[j] == want and int(r.remap[j]) >= 0:
                return xyz[int(r.remap[j])]
        return None

    for p in range(rn - 1):
        a, b = atom(p, "C"), atom(p + 1, "N")
        if a is None or b is None:
            continue
        touching = names[p] in MODIFIED or names[p + 1] in MODIFIED
        cls = "touching" if touching else ("distant" if has_mod else "control")
        yield p + 1, cls, float(np.linalg.norm(a - b))


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    print(__doc__)
    print(f"bond-length window: {CN_MIN}-{CN_MAX} A  (imported from the gate)")

    rc = 0
    for arm in sys.argv[1:]:
        sdir = Path(arm) / "structures"
        if not sdir.is_dir():
            print(f"!! {arm}: no structures/")
            rc = 1
            continue
        ids = sorted(p.name for p in sdir.iterdir() if p.is_dir())
        buckets: dict[str, list[float]] = {"touching": [], "distant": [], "control": []}
        per_pos: dict[tuple[str, int], list[float]] = {}
        n_rec_mod = 0
        skipped = []
        for rid in ids:
            try:
                r = Rec(rid, arm)
                good, msg = r.order_ok()
                if not good:
                    skipped.append(f"{rid} ({msg})")
                    continue
            except Exception as exc:                         # noqa: BLE001
                skipped.append(f"{rid} ({type(exc).__name__}: {exc})")
                continue
            saw_mod = False
            for k in range(len(r.pred)):
                try:
                    for pos, cls, d in bonds_of(r, k):
                        buckets[cls].append(d)
                        per_pos.setdefault((rid, pos), []).append(d)
                        if cls == "touching":
                            saw_mod = True
                except Exception as exc:                     # noqa: BLE001
                    skipped.append(f"{rid}#{k} ({exc})")
            n_rec_mod += int(saw_mod)

        print()
        print(f"==== {arm}")
        print(f"  {len(ids)} records, {n_rec_mod} carrying a modified residue")
        if skipped:
            print(f"  skipped: {len(skipped)} -> {skipped[:3]}")
        print(f"  {'class':<10} {'n bonds':>8} {'mean':>7} {'min':>7} {'max':>7} "
              f"{'out of window':>14}")
        for cls in ("touching", "distant", "control"):
            v = np.array(buckets[cls])
            if v.size == 0:
                print(f"  {cls:<10} {'0':>8}   (none)")
                continue
            bad = int(((v < CN_MIN) | (v > CN_MAX)).sum())
            print(f"  {cls:<10} {v.size:>8} {v.mean():>7.3f} {v.min():>7.3f} "
                  f"{v.max():>7.3f} {bad:>7} ({100.0 * bad / v.size:>4.1f}%)")

        t, d, c = (np.array(buckets[x]) for x in ("touching", "distant", "control"))
        if t.size and d.size:
            rt = ((t < CN_MIN) | (t > CN_MAX)).mean()
            rd = ((d < CN_MIN) | (d > CN_MAX)).mean()
            print(f"  WITHIN-RECORD contrast: touching {100 * rt:.1f}% vs distant "
                  f"{100 * rd:.1f}% out of window")
            print("    (same records, so allele, resolution and crystal quality cancel)")
        if t.size and c.size:
            rt = ((t < CN_MIN) | (t > CN_MAX)).mean()
            rcx = ((c < CN_MIN) | (c > CN_MAX)).mean()
            print(f"  ACROSS-RECORD contrast: touching {100 * rt:.1f}% vs unmodified "
                  f"records {100 * rcx:.1f}%")

        # ---- PAIRED BY RECORD, which is the honest unit --------------------
        # The bucket counts above treat every bond of every sample as an
        # observation, and they are not independent: samples of one record are
        # repeats of one draw, so 60 "touching" bonds is 8 records, not 60
        # observations. Quoting a rate over them would be the same error as
        # reading an aggregate over a set that is mostly controls. Each record
        # contributes its OWN touching rate and its OWN distant rate, and the
        # test is over records.
        paired = []
        for rid in ids:
            try:
                r = Rec(rid, arm)
                if not r.order_ok()[0]:
                    continue
            except Exception:                                # noqa: BLE001
                continue
            tt, dd = [], []
            for k in range(len(r.pred)):
                try:
                    for _pos, cls, v in bonds_of(r, k):
                        (tt if cls == "touching" else dd if cls == "distant"
                         else []).append(v)
                except Exception:                            # noqa: BLE001
                    pass
            if tt and dd:
                def rate(v):
                    a = np.array(v)
                    return float(((a < CN_MIN) | (a > CN_MAX)).mean())
                paired.append((rid, rate(tt), rate(dd)))

        if paired:
            print()
            print(f"  PAIRED BY RECORD (n={len(paired)} records carrying a modification)")
            print(f"    {'record':<8} {'touching':>9} {'distant':>9} {'delta':>8}")
            deltas = []
            for rid, bt, bd in paired:
                print(f"    {rid:<8} {bt:>9.3f} {bd:>9.3f} {bt - bd:>+8.3f}")
                deltas.append(bt - bd)
            dv = np.array(deltas)
            n = dv.size
            nz = int((dv == 0).sum())
            npos = int((dv > 0).sum())
            m = n - nz
            import math as _m
            kk = max(npos, m - npos)
            p = (min(1.0, 2.0 * sum(_m.comb(m, j) for j in range(kk, m + 1)) / 2 ** m)
                 if m else float("nan"))
            print(f"    mean delta {dv.mean():+.3f}; {npos}/{n} records worse at the "
                  f"modified site, {int((dv < 0).sum())} better, {nz} tied")
            print(f"    exact sign test over the {m} non-tied records: p={p:.4f}")
            if m and p <= 2.0 / 2 ** m + 1e-12:
                print(f"    NOTE: p is at its FLOOR for n={m}; the result is as strong as")
                print(f"    this record count permits and cannot be improved by samples.")

        # The worst individual bonds, named, so a claim can be checked.
        worst = sorted(((np.mean(v), rid, pos) for (rid, pos), v in per_pos.items()),
                       key=lambda x: -abs(x[0] - 1.33))[:6]
        print("  worst mean bonds (|deviation from 1.33 A|):")
        for m, rid, pos in worst:
            print(f"    {rid} C{pos}-N{pos + 1}: {m:.3f}")
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
