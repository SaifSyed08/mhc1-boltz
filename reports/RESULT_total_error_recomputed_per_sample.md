# Total error, recomputed per sample -- and what it overturns
Saif caught that `RESULT_diff_generalises_where_ft_does_not.md` formed the total as
`2(mean(m)^2 + mean(d)^2)`, squaring the MEANS. The identity holds per sample, so the total must
be averaged per sample. `scripts/analysis/total_error_paired.py` does that, verifies the identity
on the real data (max deviation 3.3e-16 to 1.8e-15 -- exact), and bootstraps arm differences
PAIRED over the shared sample index.

## The bias was real and arm-dependent
Jensen says the naive form understates by `2(var(m) + var(d))`. Measured:

| pair | zeroshot | ft | diff |
|---|---|---|---|
| 4nny/4nnx | +0.0404 | +0.0094 | +0.0134 |
| 7ciq/7cir | +0.1516 | +0.1238 | +0.1647 |
| 7ciq/7dyn | +0.0962 | +0.0670 | +0.0753 |
| 7s7e/7s7f | +0.0717 | +0.0872 | +0.0822 |
| 7s8f/7s8a | +0.0386 | +0.0297 | +0.0349 |

The understatement differs by up to **4.3x between arms on the same pair** (0.0404 vs 0.0094 on
4nny/4nnx), so the comparisons were biased, not merely shifted -- exactly the objection raised.

## Corrected: against the pretrained model, paired, 95% CI
| pair | ft | verdict | diff | verdict |
|---|---|---|---|---|
| 4nny/4nnx* | -0.7649 [-0.850, -0.681] | better (**coupling 0.889 -- interval VOID**) | -0.6232 [-0.706, -0.544] | better |
| 7ciq/7cir | +0.3683 [+0.131, +0.622] | WORSE | +0.4846 [+0.294, +0.729] | WORSE |
| **7ciq/7dyn** | +0.0944 [-0.069, +0.229] | **not resolved** | +0.1233 [-0.096, +0.313] | **not resolved** |
| 7s7e/7s7f | +0.0704 [+0.027, +0.133] | WORSE | +0.1382 [+0.100, +0.198] | WORSE |
| 7s8f/7s8a | -0.1490 [-0.180, -0.121] | better | -0.0350 [-0.063, -0.005] | better |

### What this overturns
1. **"`diff` is worse than pretrained on three of four unseen pairs" is wrong.** Correct: worse
   on **two** (7ciq/7cir, 7s7e/7s7f), **not resolved** on 7ciq/7dyn, and **better** on 7s8f/7s8a.
2. **The 7ciq/7dyn reallocation argument fails.** I claimed `diff` wins the differential there
   while its total gets worse, and called the transfer "a reallocation, not an improvement". The
   differential gain on that pair is resolved (-0.0872, CI excludes zero); **the total change is
   NOT resolved.** So on the one pair where the differential transferred, there is no measured
   cost to set against it. The reallocation claim holds on 7ciq/7cir and 7s7e/7s7f only.
3. ~~The `ft` improvement on the trained pair cannot use its paired interval.~~ **WITHDRAWN.**
   I read coupling 0.889 as voiding the interval. It does not: `coupling` is an EFFICIENCY
   statistic. A paired bootstrap of per-sample differences estimates mean(B) - mean(A) correctly
   even for arms sharing no noise at all, because then var(B - A) = var(A) + var(B), which is
   exactly the variance the resampled differences carry. Simulated with two independent arms of
   unequal variance: **93.2% coverage at a nominal 95%, at coupling 0.982.** So `ft` on the trained
   pair reads -0.7649, 95% CI [-0.850, -0.681], valid as stated; the high coupling only means the
   pairing bought little precision there, because `ft`'s total is small against `zeroshot`'s
   spread. The warning text in both scripts has been corrected -- as written it would have made me
   discard sound intervals.

## `diff` against `ft` directly -- the comparison the table above cannot make
Reading two CIs against a shared reference is not a test between the two arms, so this is paired
directly (positive = `diff` worse):

| pair | diff - ft | 95% CI | verdict |
|---|---|---|---|
| 4nny/4nnx* | +0.1417 | [+0.1211, +0.1633] | **WORSE** |
| 7ciq/7cir | +0.1163 | [-0.1281, +0.3728] | not resolved |
| 7ciq/7dyn | +0.0289 | [-0.1148, +0.1784] | not resolved |
| 7s7e/7s7f | +0.0678 | [+0.0340, +0.0990] | **WORSE** |
| 7s8f/7s8a | +0.1140 | [+0.0821, +0.1470] | **WORSE** |

**`diff` is never better than `ft` in total error: significantly worse on three of five pairs and
unresolved on the other two.** My earlier "worse on all five" overstated what was resolved.

## Where the track actually stands
* The differential loss **is specific** (gradient-matched sham still damages, ladder) and **does
  improve the differential** (keyed paired test, in-sample and on one unseen responsive pair).
* It **never improves total error relative to ordinary fine-tuning**, and degrades it on three
  pairs.
* **The SNR ordering is unaffected** -- it was computed from the differential component, which was
  never passed through the squared-means step.
