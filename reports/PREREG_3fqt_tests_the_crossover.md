# Pre-registration: 3fqt/3fqu tests the SNR crossover
Written 2026-12-15, BEFORE any 3fqt/3fqu fine-tuning run. Recorded so the prediction cannot be
adjusted after the fact.

## Why this pair, and why now
`RESULT_snr_predicts_where_the_method_helps.md` found the differential loss's benefit to be
monotone (Spearman -1.000, n=5) in SNR = true displacement / pretrained per-state CA error, with
the sign change bracketed between SNR 0.41 and 0.89. No pair measured so far sits near the
crossover, so the relationship rests on points far from it.

From `ctamp_w0` (pretrained, keyed, cross-validated against `bp_r0` to within 0.016 A on both
shared pairs): 3fqt/3fqu has rmsA 0.971, rmsB 0.475, so a mean per-state error of **0.723 A**
against a true displacement of **0.755 A**.

**SNR = 1.04.** It lands in the gap, and it is one of only two pairs this project is permitted to
train on (`ALLOWED_PAIRS`), the other being 4nny/4nnx, which is already spent. That combination
does not recur.

## The prediction
Training the `diff` arm on 3fqt/3fqu and evaluating it keyed, against the pretrained model, on
that pair:

1. **The differential gain will be small and near the sign change: between -0.030 and +0.005**,
   with -0.010 to -0.015 the interpolated expectation. For scale, the two bracketing points are
   -0.006 at SNR 0.89 and -0.043 at SNR 1.65.
2. **The total error (2m^2 + 2d^2) will NOT improve** against pretrained, because the shared cost
   transferred on every pair measured and exceeded the differential gain on three of four.
3. **The shared term will worsen by more than the differential term improves**, as it did on
   7ciq/7cir (+0.065 vs -0.006), 7ciq/7dyn (+0.078 vs -0.043) and 7s7e/7s7f (+0.054 vs +0.018).

## What each outcome would mean
* **Gain near -0.012 and total error worse** -- the SNR relationship interpolates, and the
  conclusion stands: the method reallocates error at an unfavourable rate, predictably so.
* **Gain much larger than -0.030** -- the relationship is wrong, or SNR is not what governs it.
  This is the outcome that would revive the differential objective, and it is the reason to run
  the pair rather than assume the answer.
* **Gain positive (worse) at SNR 1.04** -- the crossover is higher than 1 and the method needs
  more headroom than any available family provides.
* **Total error IMPROVES** -- would contradict the cost-transfer result on its own trained pair
  and should be treated as a measurement problem first, since 4nny/4nnx improved in total only
  because it trained there, and 3fqt/3fqu would be training there too. NOTE this asymmetry: a
  trained pair is the ONE place total error has improved, so outcome 2 is the weakest of the
  three predictions and a failure of it is the least informative.

## Guards fixed in advance
* Keyed sampling (`CAPEVAL_KEYED=1`), since the arms train keyed.
* Paired per-sample comparison with the coupling check, not a difference of two RMSEs.
* `--pairs` passed as ONE pair per job: `sbatch --export` is comma-separated and silently
  truncates a multi-pair list.
* Report the pretrained SNR from the SAME keyed zeroshot arm used for the other five pairs, not
  from `ctamp_w0`, so the x-axis is measured consistently; the `ctamp_w0` value above is the
  prior estimate that justified the run.
