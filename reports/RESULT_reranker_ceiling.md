# What a perfect reranker could buy, and why DeepRank waits

Computed 2026-12-07 on the backup machine as an independent check of the
retraction made the same day. The original computation is on a machine that is
gone; this one uses `reports/ls6/eval_val99/per_record_mean.tsv`, which is in the
repo, and a separate implementation. The figures below were produced before the
logged ones were consulted.

## The claim that was retracted

The project had been carrying this: the right pose for 7CIR is already inside the
pretrained sampling distribution and only the scoring cannot find it, so 7CIR
could go from 1.98 A to roughly 1.1 A with a geometric reranker. That framing was
the basis for taking up Ernest's DeepRank suggestion.

It is wrong, and the arithmetic is not close.

## The oracle ceiling, recomputed

An oracle is the best case for any reranker: it picks the best of the three
diffusion samples that already exist, with perfect knowledge of the answer. No
scorer can beat it on a fixed sample set.

Pretrained Boltz-1, all 99 validation records, `pre_mean` against `pre_min`:

| | oracle gain |
|---|---|
| mean over 99 records | 0.167 A |
| median over 99 records | 0.110 A |
| best single record | 1.210 A (8d5n) |

| oracle gain | records |
|---|---|
| under 0.10 A | 43 |
| 0.10 to 0.25 A | 36 |
| 0.25 to 0.50 A | 16 |
| 0.50 to 1.00 A | 3 |
| over 1.00 A | 1 |

The phosphopeptide family:

| record | mean of 3 samples | best of 3 | oracle buys |
|---|---|---|---|
| 7CIQ | 1.86 | 1.36 | 0.50 A |
| 7CIR | 1.98 | 1.82 | **0.16 A** |
| 7DYN | 1.10 | 0.75 | 0.35 A |
| 7CIS | 0.57 | 0.51 | 0.06 A |

**A perfect oracle over the existing three samples buys 0.16 A on 7CIR.** For
scale, the two deposited conformers are **2.53 A** apart in the same frame these
RMSDs use (groove-superposed; 2.16 A shape-only), so the gap is more than an
order of magnitude larger than perfect selection can close.

An earlier version of this file said "reaching the 7CIR basin needs about 0.9 A".
**That figure had no derivation** and is withdrawn: it came from subtracting
7DYN's own score of 1.10 from 7CIR's 1.98, which compares two different records
against two different truths. There is no measured in-basin RMSD for 7CIR.

At three samples the correct pose is not being drawn at all, so no reranker,
however good, can recover it. Eighty of 99 records cannot gain even a quarter of
an Angstrom from perfect selection.

## Reproduction status

Against the figures recorded before the machine was lost:

| figure | recorded | here |
|---|---|---|
| 7CIR mean to best-of-3 | 1.98 to 1.82 | 1.98 to 1.82 |
| 7CIR oracle gain | 0.16 A | 0.16 A |
| family oracle-gain range | 0.06 to 0.50 A | 0.06 to 0.50 A |
| set-wide oracle gap | 0.162 A | 0.167 A |

Three of four reproduce exactly. The set-wide figure differs by 0.005 A because
0.162 came from `scripts/confidence_test.py`, which works from a different table
and whose record set may not be identical; it is not a disagreement about the
conclusion. **This retraction is now independently confirmed by two
implementations on two machines.** It no longer carries the "verified, but not
independently" caveat that the earlier audit had to leave on it.

## What follows

- **"Scoring, not sampling" is unsupported and stays retracted.** The honest
  position is that the question is open.
- **Do not commit to DeepRank before best-of-N returns.** The experiment that
  settles it is 50 to 100 diffusion samples on 7CIQ, 7CIR and 7DYN, reporting the
  minimum distance to each deposited truth. If the right pose appears at higher N,
  the selection framing is revived and a rescorer is the correct next move. If it
  does not, the problem is generation and DeepRank is the wrong tool, which is
  worth knowing before asking Ernest for his supervisor's interest in it.
- **The pitch to Ernest should lead with the ceiling, not the hope.** A perfect
  reranker over current sampling moves the MEAN by 0.167 A and the MEDIAN by
  0.110 A. An earlier version of this line said "median" for 0.167, which is the
  mean and the more flattering of the two; the table above had it right. Neither
  is a headline, and saying so first is what makes the rest of the proposal
  credible.
