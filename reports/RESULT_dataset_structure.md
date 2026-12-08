# What the splits actually contain

All from local manifests and pulled metrics. No compute. Run 2026-12-07.

`data/processed/manifest.json` covers train (914) + validation (99); test (71)
lives in `manifest_test.json`. 914 + 99 = 1013 = manifest length, so the files
are consistent and nothing is missing.

## 0. CORRECTION to section 1 (2026-12-07)

The cluster counts first published here grouped each record by its longest
protein chain **without checking `valid`**. Some records carry invalid chains
(TCRs, extra domains) longer than the MHC heavy chain, so they were assigned to
the wrong cluster -- `7phr` was counted as minority when its valid MHC chain is
`2yez_0`.

Corrected, using only valid protein chains, the concentration is **higher**:

| split | buggy | corrected |
|---|---|---|
| train | 95.8% (8 clusters) | **96.5%** (4 clusters) |
| validation | 96.0% (4) | **97.0%** (3) |
| test | 91.5% (4) | **95.8%** (2) |

The conclusion is unchanged and slightly stronger. The real minority set in
validation is three records, not four: `7rtd`, `7rtr` (cluster `6avg_3`, 11
training records) and `8d5q` (`1tmc_0`, 20).

## 1. Every split is one allele

Grouping each record by the `cluster_id` of its **longest** protein chain (the
MHC heavy chain):

| split | n | distinct MHC clusters | largest cluster | share |
|---|---|---|---|---|
| train | 914 | 8 | `2yez_0` | **95.8%** (876) |
| validation | 99 | 4 | `2yez_0` | **96.0%** (95) |
| test | 71 | 4 | `2yez_0` | **91.5%** (65) |

The remaining clusters are tiny: 12, 11, 7, 5, 1 records in train.

**The split is not allele-held-out.** Train and validation are the same groove
cluster at 96%, so every aggregate number in this project -- including the
median peptide RMSD quoted to Ernest -- is a single-allele result, not a pMHC
result. That is not wrong, but it is a much narrower claim than "peptide-MHC
class I structure prediction", and it should be stated that way.

Peptides, by contrast, are diverse: 582 peptide clusters over 914 training
records, 426 of them singletons. So the training signal is "many different
peptides, essentially one groove".

## 2. This is the likely source of the basin collapse

876 training examples of one groove cluster is a strong prior on how a peptide
threads that specific groove. `RESULT_basin_collapse.md` finds that predictions
for every record in a sequence family converge on a single deposited conformer,
unanimously, in every family tested -- and that a phosphate or a somatic
substitution moves the answer only about as much as resampling does.

A groove prior learned from 876 near-identical examples, against which
peptide-level chemistry is a weak perturbation, is a mechanism that predicts
exactly that. It is a hypothesis, not a result: the test is whether the
collapse weakens for the handful of records in the minority MHC clusters, where
the prior had 5 to 12 examples instead of 876. That is free to run on existing
dumps and it is the next thing I would do.

## 3. Cross-split peptide leakage

Records sharing a **peptide** cluster with a training record:

| split | leaked | share |
|---|---|---|
| validation | 8 / 99 | 8.1% |
| test | 12 / 71 | 16.9% |

Validation: `7dzn` (train `4u1h`), `7tud` (`6gb5`), `7wbg` (`6lhf`, `6lhh`),
and the five-member family `7r7v`/`7r7w`/`7r7x`/`7r7y`/`7r80` (train `5im7`,
`5inc`).

So the split is cluster-disjoint on the MHC but **not** on the peptide. Worth
knowing where it came from in `src/step4_split.py`, because test is twice as
affected as validation.

**This is not the project's main leakage finding, and I should have checked
before writing this section.** `reports/ls6/RESULT_triage.md` (commit 09e49a6,
2026-11-30) already established a larger and more consequential leak: the
held-out split is by *record*, not by peptide, so 18 of the 69 held-out records
carry a peptide that checkpoint selection had already seen, with nine sequences
in both subset30 and the held-out set. The 8 train-to-validation cluster
overlaps below are a different and smaller cut of the same problem, not a new
discovery.

Median peptide RMSD, dropping the 8:

| checkpoint | top-1, all 99 | top-1, clean 91 | mean-of-3, all 99 | mean-of-3, clean 91 |
|---|---|---|---|---|
| pretrained | 0.819 | 0.795 | 0.847 | 0.789 |
| conf_pre | 1.055 | 1.035 | 1.134 | 1.119 |
| conf_abrupt1 | 0.698 | 0.666 | 0.740 | 0.701 |
| conf_abrupt1b | 0.671 | 0.656 | 0.721 | 0.709 |
| conf_fam2 | 1.139 | 1.104 | 1.174 | 1.165 |

Every shift is 0.06 A or smaller on *these* medians. **But concluding from that
that leakage is "a tidiness problem, not a results problem" was wrong** -- it is
what removes the project's significance, and that was already documented.

`RESULT_triage.md` reports cluster-bootstrap 95% CIs on the paired median
(10000 peptide resamples, matched sample counts, negative = fine-tuned better):

| checkpoint | all 99 (70 pep) | held-out 69 (51 pep) | clean held-out (51 rec, 42 pep) |
|---|---|---|---|
| abrupt run1 | [-0.114, -0.018] | [-0.108, -0.002] | [-0.114, **+0.001**] |
| abrupt run2 | [-0.090, -0.010] | [-0.105, -0.011] | [-0.110, **+0.009**] |
| b9 run1 | [-0.088, +0.015] | [-0.072, +0.030] | [-0.062, +0.049] |
| b9 run2 | [-0.107, -0.025] | [-0.131, -0.037] | [-0.129, **+0.009**] |

On the clean set **no comparison excludes zero**, against four of eight on all
99. The leak was carrying the significance.

## 4. The headline pair looks like it mixes conventions

The figure already sent to Ernest was **0.73 A fine-tuned MSA-free against
0.789 A pretrained with a 2048-row alignment**.

In the table above, 0.789 is exactly `pretrained`, mean-of-3, **clean 91**, and
0.740 is `conf_abrupt1`, mean-of-3, **all 99**. Those are different subsets.
I cannot reproduce a matched pair that yields 0.73 against 0.789.

Matched comparisons, same convention and same records:

| convention | pretrained | conf_abrupt1 | improvement |
|---|---|---|---|
| top-1, all 99 | 0.819 | 0.698 | **0.121** |
| mean-of-3, all 99 | 0.847 | 0.740 | **0.107** |
| top-1, clean 91 | 0.795 | 0.666 | **0.129** |
| mean-of-3, clean 91 | 0.789 | 0.701 | **0.088** |

The raw median gap is 0.09 to 0.13 A in the fine-tune's favour on every
convention. **That is not evidence that it beats pretrained, and recommending it
as the headline was my error.** These are unclustered point estimates with no
interval. Once peptides are the unit and the leaked records are dropped, the
CIs above all contain zero.

The established wording is `RESULT_round6.md:122-130` and `RESULT_triage.md`:
**an MSA-free fine-tuned model matches pretrained with its full MSA; it does not
beat it.** Any replacement for the 0.73 / 0.789 pair has to say "matches", and
should quote an interval rather than two medians. The convention mixing in the
original pair is still a real problem and still needs fixing -- but the fix is
not a different pair of point estimates.

## 5. RESOLVED: `conf_pre` is pretrained, single-sequence

An earlier version of this section said this could not be settled from the repo
and needed the main machine. **That was wrong -- it is documented in
`scripts/confidence_test.py:8-12`:**

> Pretrained Boltz-1, QUERY-ONLY (`data.max_seqs=1`), confidence head on
> (job 3625699). 3 diffusion samples per record, 99 records.

Corroborated by `ls6_eval_val99.slurm:62`, which cites job 3625699 as the
verified confidence configuration, and `RESULT_triage.md:297`, which references
its dumps. The docstring also records that an earlier version of *itself* said
"with its full MSA" and was corrected, and that 1.134 A matches the 1.119 A on
record for pretrained query-only against 0.847 A for full MSA -- which is
exactly the 1.055 vs 0.819 top-1 gap seen here.

So:

| dump | weights | alignment | confidence head |
|---|---|---|---|
| `pretrained` | `boltz1_conf.ckpt` | full MSA | off (no per-sample variation) |
| `conf_pre` | `boltz1_conf.ckpt` | **single-sequence** | **on** |

The conditioning and basin-collapse experiments therefore ran on **pretrained
Boltz-1 with no alignment**, which is the right baseline for an MSA-free
fine-tune, not a defect. Both reports can now say so plainly.

Still unresolved: `conf_abrupt1`, `conf_abrupt1b` and `conf_fam2`, which appear
nowhere outside my own reports.

## Open items this creates

1. ~~Identify what produced `conf_pre`~~ -- **done**, see section 5: pretrained,
   single-sequence, confidence on, job 3625699.
2. Identify `conf_abrupt1`, `conf_abrupt1b` and `conf_fam2`. `conf_abrupt1b` is
   the best checkpoint on record here (0.671 top-1) and nothing says what made
   it. These three are the remaining gap.
3. Test whether basin collapse weakens in the minority MHC clusters. Free, and
   it is the discriminating test for the groove-prior mechanism.
4. Fix peptide-level leakage in `step4_split.py`, or disclose it. Test is at
   16.9%.
5. Replace the quoted 0.73 / 0.789 pair with a matched pair.
