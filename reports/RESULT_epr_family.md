# The EPR family: one conformation from pretrained, a wrong rule from the fine-tune

Job 3654438, 2026-12-08. Four arms, `data.max_seqs=1`,
`val_binder_pocket_conditioned_prop=0.0`, `BOLTZ_SEED=20261208`, 3 diffusion
samples, 21 records dumped. Settings are echoed in `logs/eval99.3654438.out`,
so this run's configuration is verifiable rather than inferred.

Groove frame throughout: MHC heavy-chain CA superposed, peptide CA compared
where they sit, with explicit residue correspondence.

## 0. The protocol is now deterministic

Two independent runs of each checkpoint, same seed:

| checkpoint | exact matches | per-record median \|delta\| | max \|delta\| |
|---|---|---|---|
| pretrained | **99/99** | 0.0000 A | 0.0000 A |
| fine-tune | **99/99** | 0.0000 A | 0.0000 A |

Previously, unseeded: per-record median \|delta\| **0.162 A**, max **4.211 A**
(`RESULT_run_to_run.md`). So the run-to-run disagreement was entirely unseeded
RNG, not CUDA nondeterminism. **The sampling-noise floor is 0.000 A**, and every
paired comparison below has nothing in it but the effect.

## 1. Matched-depth comparison, now clean

Both arms query-only (`max_seqs=1`), pocket-free, same seed. Negative = fine-tune
better. Peptide as the resampling unit, 20000 bootstrap draws.

| record set | records / peptides | per-record median | clustered median | bootstrap 95% CI |
|---|---|---|---|---|
| all 99 | 99 / 70 | -0.234 (75/99, p=1e-5) | **-0.255** (53/70, p=2e-5) | **[-0.557, -0.120]** |
| held-out | 69 / 51 | -0.192 (52/69, p=3e-5) | **-0.248** (39/51, p=2e-4) | **[-0.405, -0.077]** |
| clean held-out | 51 / 42 | -0.192 (37/51, p=0.0018) | **-0.248** (31/42, p=0.0029) | **[-0.554, -0.044]** |

Medians: pretrained 1.1463 A, fine-tune 0.7811 A.

All three CIs exclude zero, including on the clean set with every
selection-leaked peptide removed. **Do not confuse this with the headline
claim.** This is fine-tune vs pretrained *at matched alignment depth*, i.e. with
pretrained also denied its MSA. The separate and weaker claim -- that the
fine-tune *matches pretrained using its full 2048-row MSA* -- is the one whose
clustered CI contains zero (`reports/ls6/RESULT_triage.md`). Both are true; they
are different comparisons and must not be swapped.

This also closes the open provenance item: the matched-depth result no longer
rests on an unverified assumption about `data.max_seqs`, because the setting is
in the log.

## 2. The family

Peptide `EPRSPSHSM` (MLL cleavage product N320), 7 validation records, all
HLA-B*07. Heavy chain **fully sequence-identical** across all seven (275 res),
b2m 100, 9-residue peptide, exactly three protein entities each, **no TCR**. The
model input differs *only* in the chemistry at P4, across four chemistries.

Deposited structures form two conformers **0.81 A apart** (within-A 0.11,
within-B 0.17), and the split is **not** chemistry:

- cluster **A** = 7RZD **SER**, 7RZJ **SEP**, 7S79 **E7P**, 7S7D **OSE**
- cluster **B** = 7S8F **SER**, 7S8A **SEP**, 7S8E **SEP**

See `RESULT_phosphate_placement.md` §2 for the deposited matrix.

## 3. Pretrained emits one conformation, and chemistry does nothing

Predicted vs deposited, mean over 3 samples, A. `*` marks the nearest deposit.

```
  pred           7rzd   7s8f   7rzj   7s79   7s7d   7s8a   7s8e   nearest
                  SER    SER    SEP    E7P    OSE    SEP    SEP
  7rzd   SER  *  0.80   1.29   0.83   0.81   0.87   1.41   1.33   7rzd
  7s8f   SER  *  0.68   1.08   0.72   0.70   0.73   1.21   1.13   7rzd
  7rzj   SEP  *  0.73   1.09   0.78   0.75   0.81   1.22   1.13   7rzd
  7s79   E7P     0.67   1.11   0.69*  0.66   0.73   1.23   1.15   7s79
  7s7d   OSE  *  0.62   1.08   0.65   0.62   0.69   1.20   1.12   7rzd
  7s8a   SEP  *  0.66   1.20   0.69   0.66   0.70   1.32   1.24   7rzd
  7s8e   SEP  *  0.66   1.20   0.69   0.66   0.70   1.31   1.24   7rzd
```

**All 7 predictions prefer cluster A** (mean distance to A 0.65-0.83, to B
1.13-1.34). The three records whose deposited structure is in cluster B --
7S8F, 7S8A, 7S8E -- are all predicted as A, so the model is wrong about which
conformer for 3 of 7. The rows are nearly identical to one another: swapping SER
for phosphoserine, for a phosphonate, or for a sulfate moves the output by
hundredths of an angstrom.

**This is the generalisation the project lacked.** One conformation per peptide
sequence now rests on n=7 in a second, independent family, in a single groove,
with the input differing only in chemistry -- rather than on n=3 across phospho
states of RRFSRSPIRR. And because the groove is identical across all seven,
"the model cannot distinguish information it was never given" does not apply
here: the chemistry at P4 *is* given, in the input, four different ways, and the
output does not move.

## 4. Fine-tuning creates a chemistry rule the crystals do not support

The fine-tune does respond to the chemistry -- and gets the rule wrong.

| record | P4 | deposited cluster | fine-tune prefers | mean to A | mean to B |
|---|---|---|---|---|---|
| 7RZD | SER | **A** | **B** | 0.86 | 0.81 |
| 7S8F | SER | B | B | 0.86 | 0.66 |
| 7RZJ | SEP | A | A | 0.71 | 1.10 |
| 7S79 | E7P | A | A | 0.65 | 1.01 |
| 7S7D | OSE | A | A | 0.71 | 1.06 |
| 7S8A | SEP | **B** | **A** | 0.70 | 1.13 |
| 7S8E | SEP | **B** | **A** | 0.71 | 1.14 |

The fine-tune has learned **unmodified -> cluster B, modified -> cluster A**. It
applies that rule to all seven and is right on 4, wrong on 3. The deposited
structures contain both chemistries in both clusters, so the rule it learned does
not exist in the data.

This is visible in the per-record metric and explains a direction flip: 7S8F
(deposited B, now predicted B) improves 1.08 -> 0.61 A, while 7RZD (deposited A,
now predicted B) goes 0.80 -> 0.83 A. The aggregate improvement in section 1 is
real, and in this family part of it comes from a spurious rule that happens to
pay off more often than it costs.

So the mechanism question changes shape. Pretrained is **unresponsive** to the
modification. The fine-tune is **responsive but miscalibrated**. "Inadequate
chemical conditioning" describes pretrained; it does not describe the fine-tune,
which conditions on the chemistry strongly enough to switch basins on it.

## 5. Severe phosphate misplacement does NOT generalise

`RESULT_phosphate_placement.md` §1 found 7DYN's phosphorus 2.57 A out and
7CIS's at 6.47 A after fine-tuning. In this family it does not happen.

| ckpt | record | P4 | CA | all heavy | inflation | mod atoms | P/S atom |
|---|---|---|---|---|---|---|---|
| pre | 7RZD | SER *(control)* | 0.80 | 1.34 | 1.68x | – | – |
| pre | 7S8F | SER *(control)* | 1.08 | 1.46 | 1.35x | – | – |
| pre | 7RZJ | SEP | 0.78 | 1.30 | 1.67x | 1.87 | **1.91** |
| pre | 7S79 | E7P | 0.66 | 1.01 | 1.53x | 0.87 | **0.92** |
| pre | 7S7D | OSE | 0.69 | 1.25 | 1.81x | 1.60 | **1.34** |
| pre | 7S8A | SEP | 1.32 | 1.77 | 1.34x | 1.64 | **1.71** |
| pre | 7S8E | SEP | 1.24 | 1.62 | 1.31x | 1.81 | **1.72** |
| ft | 7RZJ | SEP | 0.71 | 1.23 | 1.73x | 1.79 | 2.16 |
| ft | 7S79 | E7P | 0.63 | 1.11 | 1.76x | 1.38 | 1.20 |

The unmodified controls inflate CA -> all-heavy by **1.35-1.68x**; the modified
records inflate by **1.31-1.81x**. Those are the same range. P/S atoms sit at
**0.92-1.91 A**, comparable to the CA error, not multiples of it.

So the honest scope of §1 is narrower than it was written: **severe phosphate
misplacement is specific to RRFSRSPIRR, not a general property of the model.**
Two families, two behaviours. The 2.57 A and 6.47 A figures stand for those
records and should be quoted as such.

## 6. What is still not established

- **Why the deposited A/B split exists.** Not chemistry. Crystal form, packing,
  resolution and a genuine two-state equilibrium are all unexcluded. Until one is
  identified, the fine-tune being "wrong" about cluster membership is a statement
  about matching deposits, not necessarily about being unphysical.
- **n=2 families.** RRFSRSPIRR shows a structural phosphate effect and severe
  model error; EPR shows neither. That is suggestive and nowhere near a
  correlation.
- **The fine-tune's rule is characterised on 7 records in one groove.** Whether
  "unmodified -> one basin, modified -> another" holds elsewhere is untested; the
  13 modified-residue validation records are the place to look.
- **Three samples.** Whether the correct basin is ever generated remains open and
  needs the 100-sample run.
