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

## 1. RETRACTED: the splits are NOT one allele

**This section was wrong, and the sentence drawn from it was a false retraction
of valid numbers.** It said "every aggregate number in this project -- including
the median peptide RMSD quoted to Ernest -- is a single-allele result, not a
pMHC result." That is not true. Do not repeat it.

The error: I grouped records by the `cluster_id` of their MHC heavy chain.
`cluster_id` is Boltz's own MMseqs cluster at a loose identity threshold, and
every classical class I heavy chain -- human and murine -- exceeds it, because
they are all highly similar over alpha1/alpha2. So `2yez_0` is not an allele, it
is "classical MHC class I." Counting 96.5% of training in one cluster says
nothing about allele diversity.

Measured properly from `data/annotated_entities.json`, on the heavy-chain
entity's actual sequence:

| | records | distinct alpha1/alpha2 (first 180 aa) | distinct UniProt sets |
|---|---|---|---|
| train | 914 | **195** | **81** |
| validation | 99 | **42** | **35** |

Top training accessions: P04439 (HLA-A, 289 records), P01889 (HLA-B, 203),
P01901 and P01899 (mouse H-2K/H-2D, 72 and 64), A0A140T913 (21), and 76 others.
The training set spans HLA-A, HLA-B, mouse H-2 and HLA-E. The aggregate numbers
are pMHC numbers.

**Consequences.** The groove-prior mechanism this report built on "876 training
examples of one groove" is void -- there is no such concentration. The planned
"does the collapse weaken in minority clusters" experiment is also void: it
would have compared human against mouse, not strong prior against weak. And the
accuracy comparison already run on that basis (3 "minority" records scoring
better) was measuring the wrong thing.

Credit: found by an independent critical review, verified here by direct
computation on the entity sequences.

## 2. What the heavy-chain sequences give instead: a held-out allele axis

The same data yields something more useful than the claim it destroyed.
**41 of 99 validation records carry an alpha1/alpha2 sequence that appears
nowhere verbatim in training**; 36 of 99 carry a heavy-chain UniProt never seen
in training. That is a seen/unseen allele split, already on disk, needing no
new compute.

It matters because it tests the premise of the whole project. The MSA is largely
what tells the model which groove it is in; drop it and the model must get that
from the weights. So MSA-free should be differentially worse on unseen alleles.

Top-1 median peptide RMSD, with peptide-clustered 95% CIs:

| checkpoint | MSA | seen (n=58) | unseen (n=41) | gap |
|---|---|---|---|---|
| pretrained | full | 0.731 [0.57, 0.97] | 1.141 [0.80, 1.27] | +0.410 |
| conf_pre | none | 0.843 [0.63, 1.31] | 1.496 [1.04, 1.70] | +0.654 |
| conf_abrupt1 | none | 0.656 [0.59, 0.80] | 0.904 [0.66, 1.26] | +0.248 |
| conf_abrupt1b | none | 0.656 [0.58, 0.77] | 0.730 [0.63, 1.13] | +0.074 |

Everything is worse on unseen alleles, as expected. The suggestive part is that
the MSA-free *fine-tune* has the smallest gap and MSA-free *pretrained* the
largest.

**But the interaction is not significant and must not be claimed.** Paired
against full-MSA pretaained, per record, the difference between the unseen and
seen effect is:

    conf_abrupt1   -0.061   95% CI [-0.220, +0.124]  contains 0
    conf_abrupt1b  -0.120   95% CI [-0.291, +0.046]  contains 0

So "MSA-free fine-tuning generalises better to unseen alleles" is **not
supported** at this n -- only that the point estimates lean that way in both
runs. What *is* supported: dropping the MSA from pretrained hurts on seen
alleles by a paired median +0.111, CI [+0.009, +0.411], **excludes zero**; and
the fine-tune's CIs against full-MSA pretrained contain zero on both subsets,
consistent with the established "matches, does not beat."

This is the axis worth powering up, because it is the only one here that asks a
question nobody has answered for an MSA-free pMHC model: 41 records is too few,
but a deliberate leave-one-allele-out *training* run is a real experiment with a
real claim at the end of it, either way it lands.

## 3. Cross-split peptide leakage## 3. Cross-split peptide leakage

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
