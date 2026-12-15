# Response to the independent audit of 2026-12-15 (9f9d8b6d)
Each claim re-derived here rather than accepted. Three of its findings hit results I published
earlier today; all three stand.

## 1. The training-split reconstruction is exact -- CONFIRMED
Re-derived from `data/processed/manifest.json` and the committed lists:

    manifest records 1013 = 914 pre-cutoff (<= 2021-09-30) + 99 post-cutoff
    pre-cutoff minus validation ids -> 914, symmetric difference with train_ids.txt = 0

So the 1,013-record manifest was never the training split, and the date filter plus validation
removal reproduces `train_ids.txt` exactly.

**Membership of every pair in play:**

| pair | released | in train_ids | in validation_ids |
|---|---|---|---|
| **3fqt / 3fqu** | 2009-03-03 | **YES** | no |
| 4nny / 4nnx | 2014-11-19 | **YES** | no |
| 7ciq / 7cir / 7dyn | 2022-03-09 | no | YES |
| 7s7e / 7s7f / 7s8f / 7s8a | 2022-11-02 | no | YES |

### What this does to the 3FQT/3FQU transfer test now running
**3fqt and 3fqu are in the ORIGINAL 914-record training split, and both predate Boltz-1's
2021-09-30 pretraining cutoff.** So jobs 3680796-99 measure:

* **unseen by the capacity fine-tuning** -- true, those checkpoints trained on 4nny/4nnx only;
* **NOT held out from the original fine-tune** -- it trained on 3fqu;
* **NOT held out from Boltz-1 pretraining** -- released 2009, twelve years inside the cutoff.

It is therefore a transfer test with respect to one specific fine-tuning run, not a held-out test
of the model. Any statement from it must carry that, and it cannot be compared like-for-like with
the 7ciq/7s7e/7s8f pairs, which are genuinely post-cutoff.

### This is NOT the pre-registered experiment
`PREREG_3fqt_tests_the_crossover.md` registered predictions for **TRAINING a `diff` arm on
3fqt/3fqu**. The running jobs **score frozen checkpoints** on it. Those answer different
questions and the pre-registration does not apply to them; its predictions must not be scored
against this result. The prereg stands unspent for the training run, if it is ever made.

## 2. The SNR relationship is confounded with true displacement -- CONFIRMED
On the four held-out pairs, ranked:

| pair | per-state err | true disp | SNR | gain |
|---|---|---|---|---|
| 7ciq/7dyn | 1.405 | 2.314 | 1.65 | -0.043 |
| 7ciq/7cir | 2.070 | 1.843 | 0.89 | -0.006 |
| 7s8f/7s8a | 0.714 | 0.290 | 0.41 | +0.005 |
| 7s7e/7s7f | 0.524 | 0.143 | 0.27 | +0.018 |

    Spearman(SNR, gain)       = -1.000
    Spearman(true disp, gain) = -1.000      <- IDENTICAL ranking
    ranking by SNR       == ranking by true displacement

**The denominator does no work.** True displacement alone orders the four held-out pairs exactly
as the ratio does, so these data cannot distinguish "the gain tracks signal relative to the error
floor" from the simpler and nearly tautological "the gain tracks how much true displacement there
is to capture". `RESULT_snr_predicts_where_the_method_helps.md` is downgraded to exploratory;
its mechanistic reading is not supported by its own rows.

What would separate them: a pair with LARGE true displacement and LOW per-state error, or the
reverse. None of the five has that -- the two quantities are correlated across this set
(Spearman(per-state err, gain) = -0.800 on its own).

## 3. The sham confounds the permuted target with the conditioning module -- CONFIRMED
From `ARM_SPEC` in `scripts/finetune_capacity.py`:

    "diff": (False, True)     conditioning OFF, differential loss ON
    "both": (True,  True)     conditioning ON,  differential loss ON, CORRECT target
    "sham": (True,  True)     conditioning ON,  differential loss ON, PERMUTED target

`sham` differs from `diff` in **two** ways. The comparison that isolates the permuted target is
**sham vs `both`**, not sham vs diff or sham vs zeroshot -- which is what I used.

* **On the ladder the conclusion survives**, because `both` and `diff` landed on the same value:
  sham 2.269 against both 0.374 is the same +1.895 separation. So the ladder claim holds, but it
  was argued from the wrong contrast.
* **On the sampled endpoint it does NOT yet hold.** Only zeroshot, ft, diff and sham were
  sampled. `both` was never evaluated as an ensemble, so the clean contrast does not exist and
  `RESULT_sham_specificity_sampled.md` overstates what its numbers support. One eval job fixes it.

The audit's further point is also right and not fixed by adding `both`: the permutation is
redrawn every step, so `sham` has an INCONSISTENT target. Its damage could come from
inconsistency rather than from wrongness, and no arm in the set separates those. A fixed
permutation held across all 200 steps would.

## 4. Accepted without re-derivation, queued
* `phosbench_4nn_3fq.txt` existed only on the cluster -- **fixed, now tracked** (it was written by
  an `ssh printf`, which is exactly the untracked-input problem the audit describes).
* Benchmark pooling: the four held-out comparisons span **three canonical sequences, one with
  large changes**, and the two responsive pairs share the unmodified record 7ciq. Every "n=4"
  in my reports overstates independence.
* The `n = min(len(...))` truncation in `paired_arm_diff.py` and `total_error_paired.py` silently
  accepts mismatched sample counts, and neither enforces the main scorer's fit limit.
* The overwrite guard in `ls6_finetune_capacity.slurm` fires after training (observed on 3680234)
  and any non-empty `CAP_FORCE` bypasses it.
* Train/eval atom-set mismatch: training uses all shared peptide atoms, sampled scoring uses
  resolved CA only.
