# 3FQT/3FQU transfer: `diff` preserves where `ft` degrades
Jobs 3680796-99. Frozen capacity checkpoints (trained on 4nny/4nnx only) scored on 3fqt/3fqu,
keyed, 50 samples. **This is NOT the pre-registered experiment** -- `PREREG_3fqt_tests_the_
crossover.md` registered predictions for TRAINING on this pair, and nothing here is scored
against it.

## What this pair is, exactly
| property | status |
|---|---|
| unseen by the capacity fine-tuning | **yes** -- those arms trained on 4nny/4nnx only |
| held out from the ORIGINAL 914-record fine-tune | **NO** -- 3fqt and 3fqu are both in `train_ids.txt` |
| held out from Boltz-1 pretraining | **NO** -- released 2009-03-03, twelve years inside the 2021-09-30 cutoff |

So it is a transfer test with respect to one fine-tuning run, not a held-out test of the model,
and it is not comparable like-for-like with the post-cutoff 7ciq / 7s7e / 7s8f pairs.

## Result
| arm | rmsA (3fqt) | rmsB (3fqu) | shared m | **differential d** |
|---|---|---|---|---|
| zeroshot | 0.971 | 0.471 | 0.659 | **0.384** |
| ft | 0.995 | 0.427 | 0.646 | **0.414** |
| diff | 1.020 | 0.493 | 0.702 | **0.384** |
| sham | 0.948 | 0.372 | 0.572 | **0.437** |

Paired per-sample, displacement endpoint:

| comparison | mean | 95% CI | verdict |
|---|---|---|---|
| ft vs pretrained | **+0.0598** | [+0.0165, +0.1091] | **ft DEGRADES** |
| **diff vs pretrained** | **+0.0006** | [-0.0299, +0.0330] | **not resolved -- unchanged** |
| sham vs pretrained | **+0.1067** | [+0.0754, +0.1408] | **sham degrades most** |
| **diff vs ft** | **-0.0592** | [-0.1136, -0.0091] | **diff better** |

**On a pair it never trained on, the differential loss does not improve the differential -- it
protects it.** `ft` degrades it by 0.060 (resolved), `diff` leaves it statistically unchanged
(+0.0006), and `diff` beats `ft` by 0.059 (resolved). The ordering diff < ft < sham matches the
specificity picture: correct target preserves, no differential term degrades, wrong target
degrades most.

This is a different claim from the earlier one. On 7ciq/7dyn `diff` showed a small resolved
*gain*; here it shows *preservation* against a real loss. "Do no harm where ordinary fine-tuning
harms" is a weaker but cleaner benefit, and it is the first thing in this track that holds on a
pair outside the training set without a counterbalancing cost in the same component.

## TOTAL error, and the equivalence test the preservation claim needs
Two things were missing from the version above, and both narrow it.

**Total error per sample, paired against pretrained:**

| arm | mean total | vs pretrained | 95% CI | verdict |
|---|---|---|---|---|
| zeroshot | 1.1935 | | | |
| ft | 1.2137 | +0.0202 | [-0.0670, +0.1269] | not resolved |
| **diff** | 1.3201 | **+0.1267** | [+0.0693, +0.1976] | **WORSE** |
| **sham** | 1.0606 | **-0.1329** | [-0.1870, -0.0694] | **BETTER** |

**`diff` significantly worsens total error on this pair while holding the differential flat, and
the WRONG-TARGET sham is the best arm on total error while being worst on the differential.** The
trade is now explicit and consistent in both directions: whatever protects the differential pays
in total, and whatever damages the differential gains there.

**Equivalence (TOST), rather than resting on a non-significant result:**

    diff - pretrained   mean +0.0006   90% CI [-0.0245, +0.0287]
                        -> equivalent to zero for any margin delta >= 0.0287 A
    ft   - pretrained   mean +0.0598   90% CI [+0.0225, +0.0994]
                        -> only for delta >= 0.0994 A

So `diff`'s differential change is **bounded within +/-0.0287 A, which is 0.48x `ft`'s
degradation**. That is a real equivalence statement with its margin named -- not a demonstration
of exact equality, and not licence to say the differential is "unchanged" without the bound. A
reader who cares about effects below 0.029 A is not served by this test.

**Net on 3fqt/3fqu:** `diff` buys a differential bounded within half of `ft`'s harm and pays
+0.127 in total error, resolved. That is not preservation for free.

## The sham damages an unseen pair too
`RESULT_sham_specificity_sampled.md` flagged "trained pair only" as an open gap. The sham degrades
3fqt/3fqu by +0.1067, resolved, larger than `ft`'s +0.0598. So a wrong target harms transfer as
well, not just the pair it trained on.

## It does NOT discriminate SNR from true displacement
Measured here: per-state mean error (0.971 + 0.471)/2 = **0.721**, true displacement **0.755**,
so **SNR = 1.047** -- matching the 1.04 estimated from `ctamp_w0`.

* the SNR ordering interpolates to a gain near **-0.014** at SNR 1.047;
* true displacement alone (0.755, between 7s8a's 0.290 and 7cir's 1.843) interpolates to
  **about 0.000**;
* observed: **+0.0006, CI [-0.030, +0.033]**.

**The interval contains both predictions**, so this pair does not separate them. It is consistent
with the displacement-only account and does not refute the SNR one. Separating them still needs a
pair with large displacement and low per-state error, or the reverse, and none exists in this set.

## Caveats
* `rmsA` is 2.1x `rmsB` in every arm: the UNMODIFIED 3fqt is predicted far worse than the
  phosphorylated 3fqu. That is the fourth independent appearance of this asymmetry.
* The shared term moves little and inconsistently (0.659 / 0.646 / 0.702 / 0.572); no arm improves
  it, and `sham` has the best value while being worst on the differential.
* One pair, one seed, one record set, and a pair Boltz-1 saw in pretraining.
