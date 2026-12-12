# Two evals of the same checkpoint differ by 0.046 Å — the val99 resolution floor

2026-12-12. **Zero GPU** — both runs were already on disk and had never been
compared to each other.

## The measurement

`GOAL.md:48` quotes **0.744 Å (all 99)** for "abrupt run 1". That figure is the
pooled median of **two separate eval runs of one checkpoint**
(`runs/ls6_msa_abrupt/last.ckpt`):

| eval run | n | median `pep_rmsd` |
|---|---:|---:|
| `abrupt_last_d1` | 99 | **0.7134** |
| `abrupt_d1_r2` | 99 | **0.7589** |
| | | **difference 0.0455** |

Same checkpoint, same 99 records, same metric, same convention (per-record mean
across diffusion samples, then median across records). The only difference is
the stochastic diffusion sampling. **So 0.046 Å is the run-to-run resolution
floor of this metric at n=99 with three samples per record.**

## Why it matters more than it looks

**No val99 difference smaller than ~0.046 Å means anything**, and several
quantities the project cares about are near or below it:

- The MSA-enabled fine-tune-vs-pretrained comparison is quoted at
  **0.03–0.08 Å** — i.e. straddling this floor. That comparison was already
  flagged as inside a 0.171 Å run-to-run spread; **this is the tighter,
  single-checkpoint version of that caveat and it is the one to quote**, because
  0.171 pooled across recipes while 0.046 isolates sampling alone.
- Two runs of the same recipe already disagreed by 0.08 Å (`b9` run1 −0.001,
  run2 −0.081). That is under 2× this floor.
- Any claim of the form "checkpoint A beats checkpoint B by X" needs **X well
  above 0.046**, measured from more than one eval per checkpoint.

**The matched-depth −0.248 Å result is safe**: it is 5× the floor and has its own
clustered CI [−0.781, −0.109].

## What it does not say

- It is **one pair of runs on one checkpoint**. A proper floor would be several
  repeats on several checkpoints; 0.046 is a single estimate of the spread, not
  a confidence interval on it. It could be optimistic or pessimistic.
- It is specific to **three diffusion samples per record**. More samples per
  record would shrink it; the pooled 6-sample figure (0.744) should be more
  stable than either 3-sample run.
- It does **not** explain a 0.058 Å gap found separately between
  `best-epoch=01-step=288.ckpt` (0.802) and this `last.ckpt` pair — that is a
  different checkpoint, not a repeat, and 0.058 is only slightly above the floor,
  so the two checkpoints are **not** cleanly distinguishable on this evidence
  either.

## How it came up, which is the lesson

Found while running a paired steering-on/off comparison, where the first arm
returned 0.802 against an expected 0.744. The gap turned out to be a
**checkpoint mix-up** — `best-epoch=01-step=288.ckpt` was run where the
canonical figure comes from `last.ckpt`. Chasing that discrepancy is what
surfaced the two historical runs and the fact that nobody had differenced them.

**Standing rule: before quoting any difference on a metric, measure that
metric's run-to-run spread on identical inputs.** Three results on this project
have already been voided by effects smaller than their own noise.
