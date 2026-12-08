# What the splits actually contain

All from local manifests and pulled metrics. No compute. Run 2026-12-07.

`data/processed/manifest.json` covers train (914) + validation (99); test (71)
lives in `manifest_test.json`. 914 + 99 = 1013 = manifest length, so the files
are consistent and nothing is missing.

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

**It barely moves the numbers**, which is the reassuring part. Median peptide
RMSD, dropping the 8:

| checkpoint | top-1, all 99 | top-1, clean 91 | mean-of-3, all 99 | mean-of-3, clean 91 |
|---|---|---|---|---|
| pretrained | 0.819 | 0.795 | 0.847 | 0.789 |
| conf_pre | 1.055 | 1.035 | 1.134 | 1.119 |
| conf_abrupt1 | 0.698 | 0.666 | 0.740 | 0.701 |
| conf_abrupt1b | 0.671 | 0.656 | 0.721 | 0.709 |
| conf_fam2 | 1.139 | 1.104 | 1.174 | 1.165 |

Every shift is 0.06 A or smaller and they all move the same direction (clean is
*better*, i.e. the leaked records were not the easy ones). The leakage is a
tidiness problem, not a results problem. It should still be fixed and disclosed.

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

**The direction of the claim survives every convention** -- the fine-tune beats
the pretrained baseline by 0.09 to 0.13 A -- so the substance is fine. But the
specific pair of numbers quoted should be replaced with a matched pair, and
which convention was used should be stated. I would quote top-1 on all 99:
**0.819 -> 0.698**.

## 5. `conf_pre` is not the same thing as `pretrained`

They differ by a lot: 1.055 against 0.819 top-1. Most likely `conf_pre` is the
pretrained model run **without** an MSA and `pretrained` is the same weights
**with** one, which would make the MSA worth ~0.24 A and would mean the
MSA-free fine-tune (0.698) beats MSA-assisted pretrained (0.819) -- the actual
headline.

**I have not confirmed this**, and it matters for how the conditioning and
collapse experiments are described, since both were run on `conf_pre`. Until
it is checked, those results should be labelled "pretrained, MSA-free" with the
caveat that the label is inferred. Resolving it needs the eval configs for the
two runs.

## Open items this creates

1. Confirm `conf_pre` vs `pretrained` from the eval configs. Cheap, blocks
   correct labelling of two reports.
2. Record provenance for `conf_abrupt1b` and `conf_fam2`, still absent from the
   repo. `conf_abrupt1b` is the best checkpoint here (0.671 top-1) and nothing
   says what produced it.
3. Test whether basin collapse weakens in the minority MHC clusters. Free, and
   it is the discriminating test for the groove-prior mechanism.
4. Fix peptide-level leakage in `step4_split.py`, or disclose it. Test is at
   16.9%.
5. Replace the quoted 0.73 / 0.789 pair with a matched pair.
