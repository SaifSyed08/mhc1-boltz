# The differential loss helps exactly where the signal exceeds the model's error floor
Keyed arms, 50 samples per pair. "SNR" = true peptide displacement / the PRETRAINED model's mean
per-state CA error. "diff d gain" = change in the differential component against pretrained
(negative = better). `*` = the pair the models trained on.

| pair | mean per-state rms | true displacement | **SNR** | **diff d gain** |
|---|---|---|---|---|
| 4nny/4nnx* | 0.722 | 1.698 | **2.35** | **-0.250** |
| 7ciq/7dyn | 1.405 | 2.314 | **1.65** | **-0.043** |
| 7ciq/7cir | 2.070 | 1.843 | **0.89** | -0.006 |
| 7s8f/7s8a | 0.714 | 0.290 | **0.41** | +0.005 |
| 7s7e/7s7f | 0.524 | 0.143 | **0.27** | +0.018 |

**Spearman rank correlation: -1.000** (perfect order, n=5; Pearson -0.897 on raw values). Dropping
the trained pair leaves the order perfect on the four unseen pairs as well.

The gain changes sign between SNR 0.41 and 0.89. **The differential objective starts helping only
once the true state difference is comparable to the model's own per-state error.**

## Why this is the most useful thing the capacity track produced
It explains every result in the track with one number, and it was not fitted:

* 4nny/4nnx responds (SNR 2.35) -- and it is also the only pair where total error improves.
* 7ciq/7dyn shows the one real off-target differential gain (SNR 1.65).
* 7ciq/7cir, a strongly responsive pair by crystallography, does not respond at all (SNR 0.89):
  the model's per-state error of 2.07 A EXCEEDS the entire true displacement of 1.843 A.
* Both controls get worse (SNR 0.41, 0.27), which is the expected sign -- a model pushed toward
  larger state differences must overshoot where the true difference is near zero.

So "which families respond" was never mainly a question about phosphorylation chemistry. On this
evidence it is a question about **whether Boltz-1 predicts the peptide accurately enough for the
state difference to be visible above its own error**, and the crossover sits at SNR ~ 1.

## What follows for the project
**Strengthening the differential objective cannot fix a pair whose SNR is below 1**, because the
quantity it optimises is buried under the per-state error. That is a structural limit, not a
weighting problem, and it is why the lambda scan and the midpoint penalty are not worth running
next: both reweight the same two terms without lowering the error floor.

The actionable target is the **shared error**, which is the floor itself. It is 0.51-1.86 A
across these pairs against true displacements of 0.14-2.31 A, it is dominated by m_resid rather
than m_trans (shared SHAPE error, 1.9-3.2x, not sliding), and it degrades under every fine-tuning
arm tested here. Lower it and pairs cross into the regime where a differential objective can work.

## Limits
* **n=5 pairs, four unseen.** A perfect rank order over four unseen points occurs by chance about
  8% of the time, so this is suggestive, not established. It needs 3fqt/3fqu and the EPR family
  (7rzd/7rzj, 7s8f/7s8a already included) to be worth more.
* **SNR uses the pretrained error, which the method then changes.** The relationship is between
  a property measured BEFORE fine-tuning and the effect of fine-tuning, which is the useful
  direction for prediction but does not establish that lowering the error floor would move a pair
  across the crossover -- that is the hypothesis, not a finding.
* **The crossover location is bracketed only between 0.41 and 0.89.** No pair sits near 1.
