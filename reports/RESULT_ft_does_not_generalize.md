# Ordinary fine-tuning does not generalise off the trained pair
Jobs 3680213 (`ft`) and 3680214 (`zeroshot`), `phosbench_bp9`, 50 samples per record, same hydra
pipeline as every baseline. Both checkpoints were fine-tuned on **4nny/4nnx only**; the other
four pairs were never trained on.

## PRIMARY: full-vector displacement error (A)
| pair | zero-motion | zeroshot | ft | **ft - zeroshot** | trained on? |
|---|---|---|---|---|---|
| 7ciq/7cir | 1.843 | 2.040 | 2.049 | **+0.009** | no |
| 7ciq/7dyn | 2.314 | 2.298 | 2.328 | **+0.030** | no |
| **4nny/4nnx** | 1.698 | 1.019 | **0.491** | **-0.528** | **YES** |
| 7s7e/7s7f (control) | 0.143 | 0.569 | 0.569 | **0.000** | no |
| 7s8f/7s8a (control) | 0.290 | 0.593 | 0.515 | **-0.078** | no |

**The entire gain is confined to the pair it trained on.** 0.528 A in sample; +0.009, +0.030,
0.000 and -0.078 out of sample. Three of the four unseen pairs are unchanged or slightly worse.

## The decomposition says the same thing, and locates the damage
| pair | arm | rmsA | rmsB | shared m | diff d |
|---|---|---|---|---|---|
| 7ciq/7cir | zeroshot | 1.834 | 2.212 | 1.777 | 0.993 |
| | ft | 1.920 | 2.277 | **1.853** | 1.001 |
| 7ciq/7dyn | zeroshot | 1.834 | 0.943 | 0.944 | 1.129 |
| | ft | 1.920 | 0.898 | **0.980** | 1.148 |
| **4nny/4nnx** | zeroshot | 0.690 | 0.758 | 0.538 | 0.502 |
| | **ft** | **0.349** | **0.434** | **0.311** | **0.243** |
| 7s7e/7s7f | zeroshot | 0.546 | 0.469 | 0.438 | 0.260 |
| | ft | 0.572 | 0.499 | **0.477** | 0.251 |
| 7s8f/7s8a | zeroshot | 0.688 | 0.800 | 0.690 | 0.271 |
| | ft | 0.626 | 0.754 | 0.646 | 0.242 |

On the trained pair both halves improve by 42-52% (m 0.538->0.311, d 0.502->0.243). On the two
responsive unseen pairs the SHARED term gets worse (+0.076, +0.036) and the differential barely
moves (+0.008, +0.019). **7ciq's own rmsA degrades from 1.834 to 1.920** -- and 7ciq is the
unmodified record shared by both responsive pairs, so a single unseen structure got 0.086 A
worse from training on a different family.

That is memorisation with mild negative transfer, and it is visible in the half the fine-tune
was not even aiming at.

## What this does and does not establish
**Does:** fine-tuning on ONE pair, 200 steps, lr 1e-5, produces a large in-sample gain and no
out-of-sample gain. Everything reported from the capacity test -- `ft` beating `diff`, the 0.19 A
ladder contrast, the hybrid's 0.04 A edge -- was measured on that one pair and now has to be
read as in-sample.

**Does not:** show that fine-tuning cannot work. n=1 family is the weakest possible
generalisation test and overfitting is the expected result, not a discovery. The untested
condition is multi-family training, and `ALLOWED_PAIRS` admits exactly two families
(4nny/4nnx and 3fqt/3fqu), so the strongest available test is a two-family fit with
leave-one-out -- which has n=1 held-out family and will not settle much either.

**And one thing worth keeping in view:** 4nny/4nnx is PRE-CUTOFF, inside Boltz-1's own training
data. So the only pair where fine-tuning helped is the one the base model had already seen.

## RETRACTED: "the model invents displacement where there is none"
An earlier version of this section read the 7s7e/7s7f row (true displacement 0.143 A, both arms
0.569) as the model inventing motion on a control. **That is wrong**, and checking the same
question on every pair in `bp_r0` refutes it -- the predicted displacement MAGNITUDE tracks the
true one where it is small and falls short where it is large:

| pair | true \|displacement\| | predicted \|dp\| (bp_r0) |
|---|---|---|
| 7s7e/7s7f | 0.143 | **0.193** |
| 7s8f/7s8a | 0.290 | **0.299** |
| 4nny/4nnx | 1.698 | 1.015 |
| 7ciq/7cir | 1.843 | 0.752 |
| 7ciq/7dyn | 2.314 | 0.561 |

On the controls the model predicts very nearly the right small displacement. It is
UNDER-RESPONSIVE on the responsive pairs, which is the project's original premise, and it does
not fabricate motion on the controls. The retracted claim came from reading one row of one run
instead of the comparison that was already available at zero cost.

## AN UNEXPLAINED 2x DISCREPANCY, which this exposed
The same pretrained weights give different control-pair numbers in the two runs:

| pair | bp_r0 \|dp\| / RMSE | capeval_zeroshot \|dp\| / RMSE |
|---|---|---|
| 7s7e/7s7f | 0.193 / 0.298 | **0.493 / 0.569** |
| 7s8f/7s8a | 0.299 / 0.448 | 0.431 / 0.593 |
| 4nny/4nnx | 1.015 / 0.993 | 1.151 / 1.019 |
| 7ciq/7cir | 0.752 / 1.913 | 1.286 / 2.040 |

4nny/4nnx agrees to 2.6% and 7s7e/7s7f disagrees by 91%. `capeval_zeroshot` is the pretrained
checkpoint re-saved through `finetune_capacity.py` and evaluated under
`mhc1_eval_phosbench_bp9_s50.yaml`; `bp_r0` came from a different config. Candidate causes --
a different validation split changing how records are cropped or how deep the MSA is, or the
checkpoint round-trip picking raw weights where the baseline used EMA -- are untested.

**What this does and does not affect.** The generalisation conclusion is a WITHIN-RUN comparison
(`ft` against `zeroshot`, same config, same records, same sampler), so it stands. What does NOT
stand is any comparison of these absolute numbers against the baseline arms, and the control-pair
rows above should not be quoted against `bp_r0`'s until the discrepancy is explained.
