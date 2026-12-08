> **WARNING added 2026-12-08 (second independent audit).** This report states
> "72 peptide clusters over 99 records". An independent reimplementation could
> reproduce **70** (raw entity sequences, chain-corrected, and X->"?" all give
> 70) and **69** (X normalised to the parent residue, which is correct), but
> **72 under no scheme at all**. Every peptide-clustered bootstrap and every CI
> below therefore rests on a clustering nobody can now reconstruct. **Treat the
> CIs in this report as unverified** until the clustering is re-derived. The
> correct count for these 99 records is 69.

# The same checkpoint, run twice

Run 2026-12-07. No new compute -- this came out of resolving which checkpoint
each `conf_*` dump used.

## The four dumps are two checkpoints, each run twice

From the eval logs on LS6 (`logs/eval99.<job>.out`, the `== name: ckpt ->` line):

| dump | job | checkpoint |
|---|---|---|
| `conf_pre` | 3625699 | `data/assets/boltz1_conf.ckpt` (pretrained) |
| `conf_fam2` | 3635665 | `data/assets/boltz1_conf.ckpt` -- **the same** |
| `conf_abrupt1` | **3625696** | `runs/ls6_msa_abrupt/last.ckpt` |
| `conf_abrupt1b` | 3625709 | `runs/ls6_msa_abrupt/last.ckpt` -- **the same** |

This closes the provenance gap flagged in `RESULT_dataset_structure.md` and
corrects a labelling error in `RESULT_basin_collapse.md`, which treated these as
four distinct models. They are two: pretrained, and abrupt run 1.

It also means the KRAS families (dumped under `conf_abrupt1b`) were predicted by
the **fine-tune**, and the QASQEVKNW family (`conf_fam2`) by **pretrained** --
not by unknown checkpoints.

`conf_fam2` additionally dumped `5im7` and `5inc`, which are *training* records
in the leaking QASQEVKNW peptide cluster. So that run was already an
investigation of the leak documented in `RESULT_triage.md`; the leak was known.

## How much do two runs of one checkpoint disagree?

Paired over the 99 validation records.

| | pretrained (`conf_pre` vs `conf_fam2`) | fine-tune (`conf_abrupt1` vs `conf_abrupt1b`) |
|---|---|---|
| top-1 median | 1.055 vs 1.139 → **0.083** | 0.698 vs 0.671 → **0.027** |
| mean-of-3 median | 1.134 vs 1.174 → 0.040 | 0.740 vs 0.721 → 0.019 |
| per-record median \|Δ\| | **0.162** | **0.064** |
| per-record mean \|Δ\| | 0.324 | 0.103 |
| per-record max \|Δ\| | 4.211 | 0.619 |
| records identical to 3 dp | 0 / 99 | 0 / 99 |

Nothing is reproducible to three decimals, so sampling is not seeded
deterministically across jobs.

**Two things follow, and the first one matters most.**

**1. The headline effect is below the noise.** An earlier version of this
section set the 0.09-0.13 A figure against the 0.083 A rerun shift. That was not
a like-for-like comparison: 0.09-0.13 is a difference of **unpaired** medians,
the same error this project already retracted for the reranker. Paired per
record:

| comparison | unpaired median gap | **paired median** | peptide-clustered 95% CI |
|---|---|---|---|
| conf_abrupt1 vs pretrained, top-1 | -0.121 | **-0.069** | [-0.118, +0.026] |
| conf_abrupt1 vs pretrained, mean-of-3 | -0.107 | **-0.055** | [-0.107, +0.006] |
| conf_abrupt1b vs pretrained, top-1 | -0.148 | **-0.032** | [-0.089, +0.040] |
| conf_abrupt1b vs pretrained, mean-of-3 | -0.127 | **-0.034** | [-0.126, +0.005] |

(20000 bootstrap draws, peptides as the resampling unit, 72 peptide clusters over
99 records.) The honest paired effect is **0.03 to 0.07 A**, which is *below* the
0.083 A rerun shift rather than one-to-one-and-a-half times it. The conclusion
is unchanged and strengthened: **matches, does not beat**, now by an independent
route from `RESULT_triage.md`'s cluster bootstrap. Quote the paired figure.

**2. The fine-tune is markedly more consistent than pretrained.** Per-record
median |Δ| is 0.064 A against 0.162 A, and the worst record moves 0.619 A
against 4.211 A: a **2.5x** reduction on absolute |Δ| (median 2.52x, mean 3.15x,
top-1 median 2.13x), over 99 records and two independent runs. Not driven by the
worst record -- dropping 7wj3 (|Δ| = 4.211) moves the pretrained mean only 0.324
to 0.285, and the quartiles shift wholesale (q25/q75/q90 = 0.068/0.310/0.671
against 0.027/0.124/0.240).

**But 2.5x is partly a scale effect.** The fine-tune's errors are smaller to
begin with (top-1 median 0.698 against 1.055) and rerun noise scales with error.
Normalising each |Δ| by that record's own local mean, the ratio is **1.60x**.
Quote both: 2.5x on absolute |Δ|, 1.6x once normalised for scale. The direction
survives either way; the magnitude does not.

This is the defensible, set-wide version of a claim that was made and withdrawn
earlier on a single record. `RESULT_basin_collapse.md` reported that
fine-tuning narrowed 7CIR's sample spread, and that claim was retracted because
7CIQ's spread went the other way and n was 3. The present measurement does not
depend on either: it is 99 records, and the direction is unambiguous.

Taken with the basin-collapse direction -- every family's predictions converging
on one deposited conformer, more tightly after fine-tuning -- the coherent
reading is that **fine-tuning sharpened the output distribution without moving
its centre measurably closer to the truth.** More consistent, not more accurate.
That is one sentence, it rests on n=99 rather than n=3, and it is the most
defensible thing in this project right now.

## 3. The result that was buried: at matched depth, the fine-tune does beat pretrained

`conf_pre` is pretrained run single-sequence; `conf_abrupt1` is an MSA-free
fine-tune. Comparing those two is the apples-to-apples comparison, and it is the
only one in this project whose CI excludes zero:

| comparison | paired median | records better | peptide-clustered 95% CI |
|---|---|---|---|
| conf_abrupt1 - conf_pre, top-1 | **-0.175** | 69/99 | [-0.464, -0.070] **excludes 0** |
| conf_abrupt1 - conf_pre, mean-of-3 | **-0.261** | 78/99 | [-0.497, -0.113] **excludes 0** |
| conf_abrupt1b - conf_pre, top-1 | -0.162 | 71/99 | [-0.576, -0.111] **excludes 0** |
| conf_abrupt1b - conf_pre, mean-of-3 | -0.277 | 75/99 | [-0.480, -0.118] **excludes 0** |

It replicates across both runs of each checkpoint. **This is the strongest
quantitative claim available here and it had been left out**, because attention
was on the comparison against full-MSA pretrained, where the answer is "matches".
Both are true and they are different questions: fine-tuning buys 0.17-0.26 A at
equal alignment depth, and that gain is about the size of what a full MSA would
have bought pretrained -- which is why the two end up level.

**Caveat:** this rests on `conf_abrupt1` also being single-sequence, which is
*not* recorded anywhere (see below). If it ran with a full alignment the
comparison is confounded and this table is void. Settle that before quoting it.

## Why this is an upper bound, not a clean measurement

**The two runs are not verified to share settings.** The eval wrapper passes
alignment depth through `EVAL_MAX_SEQS` (`ls6_eval_val99.slurm:60`) but the logs
do not echo `EXTRA_ARGS`, so I cannot confirm from them that both runs of a
checkpoint used the same depth.

What is known: `conf_pre` is query-only, `data.max_seqs=1`, documented at
`scripts/confidence_test.py:8-12` for job 3625699. `conf_fam2`'s per-rank
medians are 0.99, 1.17 and 1.23 A, in the same range and nothing like the
0.847 A on record for pretrained with a full MSA. So both are very probably
query-only, and `conf_abrupt1`/`conf_abrupt1b` come from adjacent job ids in one
submission wave.

But "very probably" is not verified. If the two runs of a checkpoint differed in
depth, part of the disagreement above is a settings effect rather than seed
noise. **So treat these numbers as an upper bound on run-to-run noise.** That
weakens point 1 only in degree -- a smaller noise floor would still leave the
effect inside a few multiples of it -- and it does not touch point 2, where the
*comparison between* checkpoints of their own self-consistency is what carries
the result.

Settling it needs the submit commands for jobs 3625696, 3625699, 3625709 and
3635665. Those are in the shell history or the sbatch wrapper invocations, not
in the logs. `ls6_unfrozen.slurm:116` echoes only the torchrun line, and no run
directory holds a config snapshot, so the logs cannot answer it.

Note on job ids: three jobs targeted `conf_abrupt1`. 3625664 **failed** after
3:19 (14-line log ending `!! conf_abrupt1 failed`), 3625679 ran but its
`structure_dump` failed on every record, and **3625696** is the producer -- it
ran 05:06:05-05:24:48 and the dumps are stamped 05:10:05-05:10:35, inside that
window. `ls6_eval_val99.slurm:58` does `rm -rf "$out"`, so the last writer wins.

## What to run

1. **Two seeds per checkpoint, settings pinned and echoed.** Cheap, and it turns
   the upper bound into a real noise floor. Every future comparison needs it to
   be interpretable, so it should come before more checkpoints.
2. Make the eval echo its full `EXTRA_ARGS` into the log. One line; it is why
   this report has a caveat section.
3. Report any checkpoint comparison as a difference against this floor, not as
   two medians.
