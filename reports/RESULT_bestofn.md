# Best-of-N: the correct phosphopeptide pose is not in the distribution, and DeepRank is the wrong tool for it

Jobs 3655494 (`bon_pre`) and 3655495 (`bon_abrupt1`), both COMPLETED rc=0 on
2026-12-08, 5 h each. 5 seeds x 20 diffusion samples = 100 pooled samples per
record, 99 records, hydra eval path. Aggregated 2026-12-10 with
`scripts/bestofn_curve.py`.

**These numbers sat on disk for two days without being aggregated, and in the
meantime an audit of the deck concluded they did not exist.** They do. See §5.

## 1. The question this settles

From `scripts/ls6_bestofn.slurm`, the experiment Ernest asked for: is the
correct peptide conformer ever GENERATED, or is it absent from the sampling
distribution no matter how long you draw? The two answers imply opposite next
steps, and `RESULT_reranker_ceiling.md` could only bound the oracle at N=3
(0.167 Å mean, 0.110 Å median) and explicitly said: *"Do not commit to DeepRank
before best-of-N returns."*

## 2. Expected best-of-K peptide CA RMSD, over all 99 records

| K | 1 | 3 | 10 | 100 | gain 3→100 |
|---|---|---|---|---|---|
| pretrained, mean | 1.855 | 1.512 | 1.278 | 0.932 | **+0.580 Å** |
| pretrained, median | 1.195 | 0.938 | 0.774 | 0.558 | **+0.380 Å** |
| fine-tuned, mean | 0.972 | 0.841 | 0.748 | 0.639 | **+0.203 Å** |
| fine-tuned, median | 0.726 | 0.644 | 0.585 | 0.464 | **+0.180 Å** |

Note these are *expected* best-of-K -- an expectation over K-subsets of the
100-sample pool -- not the observed minimum of one particular draw. A single
3-sample run's observed minimum can sit below the K=3 expectation, and
comparing the two is a category error.

So **thirty-three times the sampling budget buys 0.18 Å on the fine-tune.**
That is the headline, and it is not a good headline for a rescorer.

## 3. The phospho family: the basin is never reached

| record | pre K=3 | pre K=100 | ft K=1 | ft K=3 | ft K=100 |
|---|---|---|---|---|---|
| 7CIQ | 1.729 | 1.368 | 2.416 | 2.280 | **2.092** |
| 7CIR | 2.208 | 1.838 | 2.551 | 2.403 | **1.914** |
| 7CIS | 0.473 | 0.287 | 0.445 | 0.355 | 0.259 |
| 7DYN | 0.643 | 0.319 | 0.573 | 0.416 | 0.190 |

**7CIQ and 7CIR do not come down.** At a hundred samples the fine-tune is still
at 2.09 and 1.91 Å on them, while 7CIS and 7DYN -- the same groove, the same
peptide family -- reach 0.19-0.26 Å. The problem is not selection among drawn
poses. The pose is not being drawn.

### What follows for DeepRank

By the criterion `RESULT_reranker_ceiling.md` set in advance: the right pose
does **not** appear at higher N for the records that matter, so the selection
framing is not revived and **a rescorer is the wrong next move for the phospho
family.** The work has to go into conditioning or physics.

This is worth knowing before asking Ernest for his supervisor's interest in it,
which is exactly why that report refused to commit until this returned.

### The honest caveat, and it is a real one

`RESULT_ciq_cir_anomaly.md` (same day) shows the 7CIQ/7CIR/7DYN deposits
disagree by 1.84-2.97 Å in the peptide centre, with 7CIR/7DYN 2.53 Å apart at
P6 6.77 Å. So part of 7CIR's residual 1.91 Å is **scoring against one of two
real conformers**. "The basin is never reached" is sound for a *fixed* target;
it does not establish that the model is far from *every* observed conformer.
The clean version of this experiment reports minimum distance to each deposit
separately. Not yet done, and it could soften the DeepRank verdict -- though it
cannot change the 0.180 Å set-wide gain, which is target-independent.

## 4. Sampling is not uniformly useless, and that is interesting

Pretrained, gain from K=3 to K=100:

| gain | records |
|---|---|
| over 1.00 Å | 8 |
| 0.50 to 1.00 Å | 29 |
| 0.25 to 0.50 Å | 24 |
| under 0.10 Å | 6 |

Largest: **7wj3 +9.46 Å**, 7t5m +4.79, 7ow3 +1.87, 8d5n +1.47.

So for a minority of records the correct pose *is* in the distribution and
ranking really is the bottleneck -- 7wj3 moves nine and a half Ångströms. The
sampling-vs-scoring question has **no single answer across the set**; it is
record-dependent, and the phospho family happens to sit on the bad side of it.
A rescorer targeted at the high-gain tail is a defensible idea. A rescorer
aimed at the phosphopeptide problem is not.

On the fine-tune the tail is far thinner (1 record over 1 Å, 24 under 0.10 Å),
which is consistent with the basin collapse seen on three other observables:
fine-tuning narrows the repertoire, so there is less for any reranker to find.

## 5. Why this was nearly reported as missing

The output is at `runs/eval_val99/bon_pre_s{1..5}` and
`runs/eval_val99/bon_abrupt1_s{1..5}` on LS6, under the job name `mhc1-bon`.
Nothing matching `bestofn` exists in `runs/`, no `RESULT_bestofn*.md` existed
until this file, and the backup Mac's `runs/` holds only `baseline`. A search
for "bestofn", run on the Mac, returns nothing -- which is what happened, and
the conclusion drawn was that the run had never returned.

Two lessons, both already on this project's record in other forms:

1. **A completed job whose result is not written to `reports/` is
   indistinguishable from a job that never ran.** `squeue` could not tell a
   finished job from a failed one; a results directory nobody aggregates is the
   same failure one level up.
2. **Search by job name, not by the name you expect the output to have.**
   `sacct -u saifsyed -S <date> -X -o JobID,JobName` is the authoritative list
   and takes one second.

## 6. Reproduce

```
python3 -I scripts/bestofn_curve.py bon_pre
python3 -I scripts/bestofn_curve.py bon_abrupt1
```
