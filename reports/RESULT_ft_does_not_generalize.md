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

## A note on the controls
7s7e/7s7f has a true displacement of 0.143 A -- phosphorylation barely moves that peptide -- and
both arms predict 0.569. The model invents displacement where there is none, identically before
and after fine-tuning. Predicting no motion at all beats both arms on that pair by 4x.
