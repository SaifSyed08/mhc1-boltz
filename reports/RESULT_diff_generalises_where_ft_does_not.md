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
