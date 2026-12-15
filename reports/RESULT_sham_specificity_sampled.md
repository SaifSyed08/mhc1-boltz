# Specificity holds on the primary sampled endpoint, not just the ladder
Job 3680762: the gradient-matched sham (`CAP_DIFF_SCALE=0.35`, median \|g\| 1.510 against `diff`'s
1.730) evaluated as a sampled ensemble, keyed, 50 samples, 4nny/4nnx.

## The sham reallocates error -- and only the differential gets worse
| arm | rmsA | rmsB | shared m | **differential d** |
|---|---|---|---|---|
| zeroshot | 0.732 | 0.711 | 0.540 | **0.480** |
| **sham (gradient-matched)** | 0.759 | 0.722 | **0.339** | **0.661** |
| ft (for reference) | 0.369 | 0.419 | 0.314 | 0.238 |
| diff (for reference) | 0.470 | 0.476 | 0.414 | 0.230 |

Paired against pretrained on the displacement endpoint (2d):

    PAIRED mean(sham - zeroshot) = +0.3615 A   95% CI [+0.3183, +0.4031]   SE 0.0216
    samples where the sham is better: 1 of 50

**The sham damages the differential by +0.36 A, resolved, with 1 sample of 50 going the other
way.** Meanwhile it *improves* the shared term to 0.339 -- better than `diff`'s 0.414 and close to
`ft`'s 0.314. Its total error is +0.0270 against pretrained, 95% CI [-0.058, +0.111], **not
resolved**.

So at matched gradient magnitude, training on a WRONG differential target does what any
fine-tuning on these structures does -- it improves the shared term -- and in addition uniquely
damages the differential. Nothing else in the arm set moves the differential the wrong way.

## This is the claim I retracted, now established on the right endpoint
The specificity argument previously rested on the ladder, a single denoised step
(`RESULT_sham_specificity_at_matched_gradient.md`), and I flagged that the ladder and the sampled
ensemble had already disagreed once this session. They agree here:

| endpoint | diff (correct target) | sham (wrong target, matched \|g\|) | separation |
|---|---|---|---|
| ladder sigma>=4 | -1.185 | +0.710 | 1.895 |
| **sampled differential (2d)** | **-0.500** | **+0.362** | **0.862** |

Both endpoints, same sign, same ordering. **The differential loss's benefit depends on the target
being correct, not on the magnitude of the extra gradient** -- which was the open confound, since
the original sham ran at 2.56x `diff`'s gradient and overshooting can reverse improvement.

## What it does not show
* **One sham design.** The shifted-mask sham tests a wrong PHOSPHOSITE. It does not test a wrong
  frame, a wrong atom set, or a permuted target, so "specific to the correct target" is
  established against this one alternative.
* **The total is unresolved**, so this says the sham moves error between the budget's halves, not
  that it makes the model worse overall.
* **Trained pair only.** Whether a wrong target also damages unseen pairs is untested.
