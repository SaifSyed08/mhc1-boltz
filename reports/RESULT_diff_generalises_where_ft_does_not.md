# The differential loss transfers to an unseen responsive pair; ordinary fine-tuning does not
Keyed arms (jobs 3680472/3/5/6), paired per-sample test against the PRETRAINED model, 50 matched
samples per pair. Both fine-tuned arms saw only 4nny/4nnx. Negative = better than pretrained.

| pair | regime | seen? | **diff - zeroshot** | **ft - zeroshot** |
|---|---|---|---|---|
| 7ciq/7cir | responsive | no | -0.0118 (not resolved) | **+0.0394 WORSE** |
| 7ciq/7dyn | responsive | no | **-0.0872 BETTER** | +0.0421 (not resolved) |
| 4nny/4nnx | responsive | **yes** | **-0.4991 BETTER** | **-0.4833 BETTER** |
| 7s7e/7s7f | control | no | **+0.0370 WORSE** | **+0.0130 WORSE** |
| 7s8f/7s8a | control | no | +0.0096 (not resolved) | **-0.0403 BETTER** |

## This corrects what I reported earlier
`RESULT_ft_does_not_generalize.md` concluded "the entire gain is confined to the pair it trained
on". That was measured **unkeyed and unpaired, on `ft` only**. Re-measured keyed and paired:

* For **`ft`** the conclusion holds and gets sharper -- it is significantly **worse** than
  pretrained on 7ciq/7cir, unresolved on 7dyn, worse on one control and better on the other.
  No coherent transfer.
* For **`diff`** it is **wrong**. `diff` improves an unseen responsive pair, 7ciq/7dyn, by
  **0.0872 A against the pretrained model, resolved at 95%** -- and that is 5.5x larger than its
  in-sample gain over `ft` (0.0158 A). A memorising model does not do that.

So the differential loss transfers and ordinary fine-tuning does not. The earlier claim was
produced by testing the wrong arm with the wrong instrument and no pairing.

## The transfer has the shape the mechanism predicts
`diff` helps where the true displacement is large and hurts where it is near zero:

| pair | true \|displacement\| | diff vs pretrained |
|---|---|---|
| 4nny/4nnx | 1.698 | -0.4991 better |
| 7ciq/7dyn | 2.314 | -0.0872 better |
| 7ciq/7cir | 1.843 | -0.0118 not resolved |
| 7s8f/7s8a | 0.290 | +0.0096 not resolved |
| 7s7e/7s7f | 0.143 | +0.0370 worse |

A loss that teaches larger, better-aimed state differences should help responsive pairs and hurt
controls, because on a control the correct answer is almost no difference. **That is exactly the
ordering observed**, and it was not fitted -- the control pairs were never trained on and the
prediction follows from what the objective penalises.

It is also the first coherent transfer anywhere in this project's fine-tuning or guidance work.

## THE COST TRANSFERS TOO, AND IT IS LARGER THAN THE GAIN
> **SUPERSEDED -- see `RESULT_total_error_recomputed_per_sample.md`.** Every TOTAL in this section
> was formed as `2(mean(m)^2 + mean(d)^2)`, which squares the means and understates the total by
> `2(var(m) + var(d))` -- by different amounts for different arms, so the comparisons were biased.
> Recomputed per sample with paired bootstraps: `diff` is worse than pretrained on **two** unseen
> pairs, not three; **7ciq/7dyn is NOT RESOLVED**, so the reallocation claim below fails on the
> one pair where the differential actually transferred; and `diff` is worse than `ft` on three of
> five pairs, not five. The per-component m and d values in this section are unaffected.
I flagged the shared cost as unmeasured and said it was free to check. Checked, it changes the
conclusion. The error budget is `|e_A|^2 + |e_B|^2 = 2m^2 + 2d^2`, so m and d are in the same
units and can be added:

| pair | arm | shared m | diff d | **TOTAL** | vs zeroshot |
|---|---|---|---|---|---|
| 7ciq/7cir | zeroshot | 1.861 | 0.942 | 8.701 | |
| | ft | 1.903 | 0.962 | 9.094 | +0.392 |
| | **diff** | 1.926 | 0.936 | **9.171** | **+0.470** |
| 7ciq/7dyn | zeroshot | 1.011 | 1.089 | 4.416 | |
| | ft | 1.018 | 1.110 | 4.537 | +0.121 |
| | **diff** | 1.089 | **1.046** | **4.560** | **+0.144** |
| 4nny/4nnx (trained) | zeroshot | 0.540 | 0.480 | 1.044 | |
| | **ft** | 0.314 | 0.238 | **0.310** | **-0.734** |
| | diff | 0.414 | 0.230 | 0.449 | -0.595 |
| 7s7e/7s7f | zeroshot | 0.510 | 0.130 | 0.554 | |
| | ft | 0.534 | 0.136 | 0.607 | +0.053 |
| | **diff** | 0.564 | 0.148 | **0.680** | **+0.126** |
| 7s8f/7s8a | zeroshot | 0.683 | 0.215 | 1.025 | |
| | ft | 0.636 | 0.195 | 0.885 | -0.140 |
| | diff | 0.670 | 0.220 | 0.995 | -0.031 |

**On total error `diff` is worse than `ft` on all five pairs, and worse than the pretrained model
on three of the four unseen pairs.** Per component, against pretrained, on unseen pairs only:

| pair | shared | differential | verdict |
|---|---|---|---|
| 7ciq/7cir | +0.065 | -0.006 | cost exceeds gain |
| **7ciq/7dyn** | **+0.078** | **-0.043** | **cost exceeds gain** |
| 7s7e/7s7f | +0.054 | +0.018 | cost exceeds gain |
| 7s8f/7s8a | -0.013 | +0.005 | gain exceeds cost |

**So the transfer is a REALLOCATION, not an improvement.** On 7ciq/7dyn -- the pair I reported as
the first coherent transfer in the project -- `diff` wins the differential by 0.043 in d and
loses 0.078 in m, and its TOTAL error is worse than both `ft` and the pretrained model. The
headline above is true as stated and still misleading: the differential gain is real, resolved,
and paid for at roughly twice its size out of the shared term, on the same pair, on an instrument
that can see both.

**And `ft` is no better off-target.** It too is worse than pretrained in total on 7ciq/7cir
(+0.392), 7ciq/7dyn (+0.121) and 7s7e/7s7f (+0.053), improving only on the trained pair and
7s8f/7s8a. Fine-tuning on one pair degrades the model on most others regardless of the objective.

The usable finding is therefore narrower and negative: **the differential objective moves error
between the two halves of the budget at an unfavourable exchange rate, and neither arm improves
total accuracy on a pair it did not train on.** That is a result about the method, not about
phosphorylation, and it is the thing to characterise next rather than tune.

## What this does NOT license
* **One unseen responsive pair, not two.** 7ciq/7dyn resolves; 7ciq/7cir does not (-0.0118, CI
  spans zero). So it is 1 of 2, and 7cir is the pair where the model's shared error exceeds the
  entire true state difference -- plausibly beyond reach of a differential-only fix.
* **The cost side is unchanged.** `diff` still pays 0.100 A of shared error and 10 points of
  chemistry against `ft` on the trained pair (`RESULT_capacity_keyed_the_real_answer.md`). A
  0.087 A transfer gain does not obviously pay for that, and whether the shared cost also
  transfers has NOT been measured.
* **Nothing about 3fqt/3fqu**, the second allowed family, which was not in this record set.
* **The control harm is real and resolved** (+0.0370 on 7s7e/7s7f). Any claim that this method
  helps must carry it, because controls are the part of the benchmark that tests whether a
  method invents motion.
