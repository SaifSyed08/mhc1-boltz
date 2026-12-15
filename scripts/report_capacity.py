#!/usr/bin/env python3
"""Capacity-test table: primary endpoints first, then the 2x2 contrasts.

ENDPOINT ORDER IS DELIBERATE AND IS NOT THE ONE THIS SCRIPT FIRST USED.
  PRIMARY   full-vector displacement error, against the zero-motion baseline; and
            per-state peptide RMSD to each crystal.
  SECONDARY the differential ratio and its cosine.
The ratio is a one-axis summary: a large ratio pointing the wrong way is worse than no
motion at all. The guidance track scored 8-18% "recovery" on 7ciq/7cir while its
full-vector error was worse than predicting zero motion, and that is the whole reason the
displacement error decides this test (RESULT_displacement_vector_error.md).

THE 2x2 SEPARATES THE TWO FACTORS.
  mask - ft    = what the phospho mask contributes on its own
  diff - ft    = what the differential loss contributes on its own
  both - mask  = the loss, given the mask
  both - diff  = the mask, given the loss
  both - ft    = the two together, which need not equal the sum
  sham - both  = whether any of it is specific to the real target differential
A single "we fine-tuned it" arm supports none of these contrasts.

NUMBERS HERE ARE A PROXY: computed from single denoised steps at sampled noise levels, not
from a sampled ensemble. The proxy decides which arms are worth a full evaluation through
the prediction pipeline; it is not the endpoint.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os

FACTORS = {"zeroshot": (False, False), "ft": (False, False), "mask": (True, False),
           "diff": (False, True), "both": (True, True), "sham": (True, True),
           "maskshift": (True, False)}


def summarise(d, window):
    p = os.path.join(d, "trainlog.json")
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        j = json.load(fh)
    log = j["log"]
    if not log:
        return dict(arm=j["arm"], name=os.path.basename(d), n=0)
    w = min(window, len(log))
    tail = log[-w:]
    mean = lambda k: sum(x[k] for x in tail) / len(tail)
    sd = lambda k: (math.sqrt(sum((x[k] - mean(k)) ** 2 for x in tail) / (len(tail) - 1))
                    if len(tail) > 1 else float("nan"))
    # LADDER: the cross-arm endpoint. Measured at FIXED sigmas with FIXED noise before and
    # after training, so two arms' ladder rows differ only by their weights. The per-step
    # `log` rows are measured at each step's randomly drawn sigma -- the first selftest step
    # drew sigma=0.172 and reported disp_err=0.120 A, which is a near-noiseless input, not a
    # good model. Those rows stay below as a training trace and are labelled as one.
    lad = j.get("ladder") or []
    lstart = {r["sigma"]: r for r in lad if r["phase"] == "start"}
    lend = {r["sigma"]: r for r in lad if r["phase"] == "end"}
    common = sorted(set(lstart) & set(lend))
    # The honest summary is the MID-TO-HIGH sigma band: that is where the structure is still
    # being decided. Below ~2 A of noise the denoiser is handed the answer and every arm looks
    # identical, so averaging the whole ladder would dilute any real difference toward zero.
    band = [sg for sg in common if sg >= 4.0]
    lmean = lambda src, k, keys: (sum(src[sg][k] for sg in keys) / len(keys)) if keys else None
    return dict(arm=j["arm"], name=os.path.basename(d), n=len(log), w=w,
                lad_n=len(common), lad_band=band,
                lad_disp0=lmean(lstart, "disp_err", band),
                lad_disp=lmean(lend, "disp_err", band),
                lad_rmsd_a=lmean(lend, "rmsd_a", band),
                lad_rmsd_b=lmean(lend, "rmsd_b", band),
                lad_ratio0=lmean(lstart, "ratio", band),
                lad_ratio=lmean(lend, "ratio", band),
                disp0=log[0].get("disp_err"), disp=mean("disp_err"), disp_sd=sd("disp_err"),
                zero=mean("zero_motion"),
                beats=sum(1 for x in tail if x.get("beats_zero")) / len(tail),
                rmsd_a0=log[0].get("rmsd_a"), rmsd_a=mean("rmsd_a"),
                rmsd_b0=log[0].get("rmsd_b"), rmsd_b=mean("rmsd_b"),
                ratio0=log[0].get("ratio"), ratio=mean("ratio"), cos=mean("cos"),
                loss=mean("loss"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="runs/captest")
    ap.add_argument("--window", type=int, default=20)
    a = ap.parse_args()

    dirs = sorted(d for d in glob.glob(os.path.join(a.runs, "*"))
                  if os.path.isdir(d) and not os.path.basename(d).startswith("selftest"))
    skipped = [os.path.basename(d) for d in glob.glob(os.path.join(a.runs, "selftest*"))
               if os.path.isdir(d)]
    if skipped:
        print(f"[skip] {len(skipped)} selftest run(s) excluded\n")

    rows = [r for r in (summarise(d, a.window) for d in dirs) if r is not None]
    # Factorial order, not alphabetical: the table is read as a 2x2 and "both, diff, ft,
    # mask, sham, zeroshot" hides the structure it exists to show.
    ORDER = ["zeroshot", "ft", "mask", "maskshift", "diff", "both", "sham"]
    rows.sort(key=lambda r: (ORDER.index(r["arm"]) if r["arm"] in ORDER else 99, r["name"]))
    if not rows:
        print("!! no arms found")
        return 1
    by = {}
    for r in rows:
        by.setdefault(r["arm"], r)

    f = lambda v, p=3: ("%.*f" % (p, v)) if isinstance(v, (int, float)) and v == v else "--"
    print("PRIMARY ENDPOINTS  (A; end-state = mean over the last %d steps)" % a.window)
    print("%-10s%4s%4s%11s%11s%9s%9s%11s%11s" %
          ("arm", "msk", "dif", "disp_err_0", "disp_err", "zero", "beats", "rmsd_A", "rmsd_B"))
    for r in rows:
        m, d = FACTORS.get(r["arm"], (False, False))
        if r["n"] == 0:
            print("%-10s%4s%4s   (no steps logged -- the null arm must log reps)" %
                  (r["arm"], "y" if m else "-", "y" if d else "-"))
            continue
        print("%-10s%4s%4s%11s%11s%9s%8.0f%%%11s%11s" %
              (r["arm"], "y" if m else "-", "y" if d else "-",
               f(r["disp0"]), f(r["disp"]), f(r["zero"]), 100 * r["beats"],
               f(r["rmsd_a"]), f(r["rmsd_b"])))
    # ---- THE CROSS-ARM TABLE ---------------------------------------------------------
    have = [r for r in rows if r.get("lad_n")]
    if not have:
        print("\n!! NO LADDER ROWS. Every table below is measured at each step's randomly")
        print("   drawn sigma and CANNOT be used to compare arms. Re-run with a build that")
        print("   writes `ladder` to trainlog.json.")
    else:
        band = have[0]["lad_band"]
        print(f"\nFIXED-SIGMA LADDER -- THE CROSS-ARM ENDPOINT (sigma in {band}, A)")
        print("  Identical sigmas and identical noise for every arm, so arms differ only by")
        print("  their weights. `before` is the pretrained model; it is the SAME model for")
        print("  every arm, so any spread in the `before` column is a bug, not a result.")
        print("  %-11s %3s %3s %10s %10s %8s %8s %8s %8s" %
              ("arm", "msk", "dif", "before", "after", "change", "rmsd_A", "rmsd_B", "ratio"))
        for r in have:
            m, d2 = FACTORS.get(r["arm"], (False, False))
            ch = r["lad_disp"] - r["lad_disp0"]
            print("  %-11s %3s %3s %10.3f %10.3f %+8.3f %8.3f %8.3f %8.3f" %
                  (r["arm"], "on" if m else "off", "on" if d2 else "off",
                   r["lad_disp0"], r["lad_disp"], ch,
                   r["lad_rmsd_a"], r["lad_rmsd_b"], r["lad_ratio"]))
        spread = max(r["lad_disp0"] for r in have) - min(r["lad_disp0"] for r in have)
        if spread > 1e-6:
            print(f"  !! the `before` column spans {spread:.4f} A across arms; it must be 0,")
            print("     since every arm starts from the same checkpoint on the same inputs.")
            print("     Something is seed- or arm-dependent that should not be.")
        else:
            print("  ok  the `before` column is identical across arms, as it must be.")

    print("\n  disp_err beating `zero` is the minimum bar: a model that predicts NO state")
    print("  change at all scores exactly `zero`, and the guidance track failed this test.")

    print("\nSECONDARY  (differential ratio; 1.0 = correct magnitude, cos 1.0 = correct direction)")
    print("%-10s%11s%11s%9s" % ("arm", "ratio_0", "ratio_end", "cos_end"))
    for r in rows:
        if r["n"]:
            print("%-10s%11s%11s%9s" % (r["arm"], f(r["ratio0"]), f(r["ratio"]), f(r["cos"])))

    print("\n2x2 CONTRASTS on the primary endpoint (disp_err; NEGATIVE = better)")
    def delta(hi, lo, key="disp"):
        if hi in by and lo in by and by[hi].get(key) is not None and by[lo].get(key) is not None:
            return by[hi][key] - by[lo][key]
        return None

    def noise(hi, lo):
        """SE of the difference of the two end-state means, from their own spread."""
        try:
            a_, b_ = by[hi], by[lo]
            va = (a_["disp_sd"] ** 2) / a_["w"]
            vb = (b_["disp_sd"] ** 2) / b_["w"]
            return math.sqrt(va + vb)
        except Exception:
            return float("nan")

    def real(hi, lo, k=2.0):
        """Is the contrast bigger than k SEs of itself? -0.010 A is not an effect just
        because it is negative; an earlier version of this script called it one."""
        dv, se = delta(hi, lo), noise(hi, lo)
        if dv is None or se != se or se == 0:
            return None
        return dv < -k * se
    pairs = [("mask", "ft", "the MASK alone"), ("diff", "ft", "the LOSS alone"),
             ("both", "mask", "the loss, given the mask"),
             ("both", "diff", "the mask, given the loss"),
             ("both", "ft", "both together"),
             ("maskshift", "mask", "MASK specificity (shifted should be WORSE)"),
             ("sham", "both", "LOSS specificity (permuted should be WORSE)")]
    print("  %-26s %-11s %-11s %s" % ("contrast", "delta", "2*SE", "what it isolates"))
    for hi, lo, what in pairs:
        dv, se = delta(hi, lo), noise(hi, lo)
        if dv is None:
            print("  %-26s %-11s %-11s %s  [arm missing]" % (f"{hi} - {lo}", "--", "--", what))
            continue
        verdict = "" if abs(dv) > 2 * se else "   (within noise)"
        print("  %-26s %-11s %-11s %s%s" % (f"{hi} - {lo}", f(dv), f(2 * se), what, verdict))

    dm, dd, db = delta("mask", "ft"), delta("diff", "ft"), delta("both", "ft")
    rm, rd = real("mask", "ft"), real("diff", "ft")
    print()
    if rm is not None and rd is not None:
        if rd and not rm:
            print("  -> the LOSS does the work; the mask contributes nothing beyond noise.")
        elif rm and not rd:
            print("  -> the MASK does the work; the paired loss contributes nothing beyond noise.")
        elif not rm and not rd:
            print("  -> NEITHER factor improves the primary endpoint over ordinary fine-tuning.")
            print("     On the pre-registration that is the reportable negative result: the")
            print("     architecture does not represent this rearrangement from this input.")
        else:
            print("  -> both factors help individually; check whether `both` exceeds their sum.")
    if db is not None and dm is not None and dd is not None:
        print(f"  additivity: both-ft = {f(db)} vs (mask-ft)+(diff-ft) = {f(dm + dd)}")
    dms, rms_ = delta("maskshift", "mask"), real("mask", "maskshift")
    if dms is not None and not rms_:
        print("  !! SHIFTED MASK IS NO WORSE THAN THE REAL ONE: whatever the mask buys is not")
        print("     specific to the modified residue -- it is the benefit of any extra")
        print("     per-token input. Phospho-Tune's own control, and it fired.")
    ds, rs = delta("sham", "both"), real("both", "sham")
    if ds is not None and not rs:
        print("  !! SHAM IS NO WORSE THAN BOTH: the gain is not specific to the real target")
        print("     differential. This is the arm that catches that, and it fired.")
    print("\nNEXT: judge arms on the LADDER table, not the per-step one. Only arms that")
    print("improve on the ladder are worth a sampled evaluation")
    print("through the prediction pipeline (EVAL_CKPTS=\"<arm>:<out>/final.ckpt\").")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
