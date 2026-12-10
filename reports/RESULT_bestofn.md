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

## 4. CORRECTED: there is no high-gain subpopulation. The tail is headroom.

**This section originally said the opposite and it was wrong.** It read: "for a
minority of records the correct pose *is* in the distribution and ranking really
is the bottleneck -- 7wj3 moves nine and a half Ångströms." That inference does
not survive looking at where 7wj3 lands.

Pretrained, gain from K=3 to K=100 in absolute Å:

| gain | records |
|---|---|
| over 1.00 Å | 8 |
| 0.50 to 1.00 Å | 29 |
| 0.25 to 0.50 Å | 24 |
| under 0.10 Å | 6 |

Largest: 7wj3 +9.46, 7t5m +4.79, 7ow3 +1.87, 8d5n +1.47.

Now the predictor (`scripts/bestofn_tail.py`):

| predictor | Spearman with gain, pretrained | fine-tuned |
|---|---|---|
| **best-of-1 RMSD (headroom)** | **+0.940** | +0.690 |
| peptide length | +0.132 | +0.210 |
| resolution | +0.112 | −0.181 |

**Spearman +0.940.** The high-gain records are simply the records the model is
already worst on, and they stay bad: 7wj3 goes 16.29 → **5.78 Å**, 7t5m
11.59 → **5.70 Å**. A nine-Ångström "gain" that ends at 5.78 Å is not a pose
being recovered; it is a catastrophic prediction becoming a merely useless one.
Reading the tail in absolute Å made headroom look like a discovery.

### The rate, which is the quantity that actually answers the question

Gain divided by best-of-1 removes headroom:

| | median fractional gain | Spearman(fractional gain, best-of-1) |
|---|---|---|
| pretrained | 0.250 | +0.300 |
| fine-tuned | 0.214 | **−0.078** |

**More sampling buys a roughly constant ~21-25% of whatever error you already
have, and on the fine-tune nothing predicts who benefits** (−0.078, i.e. no
relationship). There is no subpopulation for a rescorer to target. Thirty-three
times the budget is a fixed-rate discount on existing error, not a lottery with
winners worth finding.

### What this does to the DeepRank verdict: strengthens it

The honest version of Ernest's question was "can you predict in advance which
records a rescorer would help?" The answer is **yes, and the prediction is
useless**: the records that gain most are the ones already worst, you can rank
them by best-of-1 RMSD without running anything, and they remain unusable after
the gain. Pointing a rescorer at them buys a fraction of a large error.

So the earlier conclusion -- a rescorer is the wrong next move -- holds, and now
holds for the whole set rather than just the phospho family. The one caveat
worth keeping: **peptide length is a weak real signal** (+0.13 pretrained,
+0.21 fine-tuned; 7t5m is a 20-mer, 8d5n a 16-mer), so long peptides are
genuinely harder and genuinely sample-limited. That is a conditioning problem,
not a ranking one.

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
