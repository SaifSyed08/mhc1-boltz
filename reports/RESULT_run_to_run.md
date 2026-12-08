# The same checkpoint, run twice

Run 2026-12-07. No new compute -- this came out of resolving which checkpoint
each `conf_*` dump used.

## The four dumps are two checkpoints, each run twice

From the eval logs on LS6 (`logs/eval99.<job>.out`, the `== name: ckpt ->` line):

| dump | job | checkpoint |
|---|---|---|
| `conf_pre` | 3625699 | `data/assets/boltz1_conf.ckpt` (pretrained) |
| `conf_fam2` | 3635665 | `data/assets/boltz1_conf.ckpt` -- **the same** |
| `conf_abrupt1` | 3625664 | `runs/ls6_msa_abrupt/last.ckpt` |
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

**1. The headline effect is close to the noise.** The fine-tune's advantage over
pretrained is 0.09 to 0.13 A on exactly these medians. Rerunning *pretrained
against itself* moves the top-1 median by 0.083 A. So the claimed improvement is
roughly one to one-and-a-half times the run-to-run movement of a single
checkpoint. This is an independent route to the conclusion
`RESULT_triage.md` reached by cluster bootstrap -- that the leak-free CIs all
contain zero -- and it arrives there without any resampling machinery. Two
different arguments, same answer: **matches, does not beat.**

**2. The fine-tune is markedly more consistent than pretrained.** Per-record
median \|Δ\| is 0.064 A against 0.162 A, and the worst record moves 0.619 A
against 4.211 A. That is a ~2.5x reduction in run-to-run variability, measured
over 99 records and two independent runs.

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

Settling it needs the submit commands for jobs 3625664, 3625699, 3625709 and
3635665. Those are in the shell history or the sbatch wrapper invocations, not
in the logs.

## What to run

1. **Two seeds per checkpoint, settings pinned and echoed.** Cheap, and it turns
   the upper bound into a real noise floor. Every future comparison needs it to
   be interpretable, so it should come before more checkpoints.
2. Make the eval echo its full `EXTRA_ARGS` into the log. One line; it is why
   this report has a caveat section.
3. Report any checkpoint comparison as a difference against this floor, not as
   two medians.
