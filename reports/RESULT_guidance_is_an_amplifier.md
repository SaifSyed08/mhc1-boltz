> **CORRECTED 2026-12-14.** (1) At w=2 the update is D_B + 2(D_B - D_A) = 3D_B - 2D_A, so a
> factor of 3 on the difference vector is the ALGEBRAIC expectation of the formula. The measured
> 2.26-3.02x is consistent with 3 (bootstrap CIs all contain it) and is therefore NOT evidence of
> emergent amplification. Only 4nny/4nnx differs significantly, being attenuated.
> (2) Amplification does NOT explain the mechanism: after the best per-sample scalar fit, 57-70%
> of the guided difference vector's norm is residual for the post-cutoff pairs (30% for 4nnx).
> (3) The gain it measures is a projection onto one axis; on the FULL vector guidance is worse
> than predicting no motion for 7ciq/7cir. See RESULT_displacement_vector_error.md.

# Corrected: guidance AMPLIFIES the signed projection the model already has
Supersedes the test in RESULT_does_conditioning_signal_predict_gain.md, which measured the wrong
quantity. Re-analysis of existing arms; no new compute; configuration frozen.

**I tested |dpred|, the UNSIGNED total divergence between the two predictions. The amplification
hypothesis is about the SIGNED projection onto the experimental displacement. Tested correctly, it
is SUPPORTED and sharply so: at w=2 the mean signed projection is a near-constant multiple of the
same pair's w=0 value -- about 2.3-3.0x for the post-cutoff pairs at every seed. Guidance is an
amplifier, not a generator. 7cir fails at seed 16 because the model's OWN unguided signed
projection was weak there (0.052 A against 0.126 and 0.100), and amplification multiplied the
weakness faithfully. Double phosphorylation also improves DIRECTION independently of magnitude:
7dyn's directional agreement and signal-to-noise beat 7cir's at every seed.**

## Amplification factor: mean signed projection at w=2 over the same pair's w=0
| pair | sites | seed | proj w=0 | proj w=2 | factor |
|---|---|---|---|---|---|
| 7ciq/7cir | 1 | s08 | 0.126 | 0.337 | 2.67x |
| 7ciq/7cir | 1 | s15 | 0.100 | 0.302 | 3.02x |
| 7ciq/7cir | 1 | s16 | 0.052 | 0.155 | 2.98x |
| 7ciq/7dyn | 2 | s08 | 0.167 | 0.378 | 2.26x |
| 7ciq/7dyn | 2 | s15 | 0.232 | 0.560 | 2.41x |
| 7ciq/7dyn | 2 | s16 | 0.165 | 0.448 | 2.72x |
| 4nny/4nnx | 1 (TRAIN) | s08 | 0.878 | 1.219 | 1.39x |
| 4nny/4nnx | 1 (TRAIN) | s15 | 0.888 | 1.336 | 1.50x |
| 4nny/4nnx | 1 (TRAIN) | s16 | 0.929 | 1.334 | 1.44x |
| 7s8f/7s8a | control | s08/15/16 | -0.023 / -0.034 / -0.044 | -0.084 / -0.087 / -0.116 | 3.65x / 2.56x / 2.64x |
| 7s7e/7s7f | control | s08/15/16 | -0.017 / -0.026 / -0.032 | -0.109 / -0.115 / -0.125 | 6.41x / 4.42x / 3.91x |

**The controls are amplified too, in the WRONG direction, because their unguided signed projection
is already negative.** One mechanism therefore explains both halves of the specificity result: the
responsive pairs move further along the right direction and the controls further along the wrong
one, because guidance multiplies whatever signed component the conditioning already implies. The
"2.9x specificity ratio" is not guidance distinguishing responsive from control; it is guidance
faithfully scaling a distinction the unguided model had already made.
4nnx amplifies least (1.4-1.5x) and is already at 52% of its displacement unguided -- consistent
with saturation, but see the memorisation section before reading anything into that.

## It is not PURE scaling: guidance also adds coherence
Pure multiplication of a fixed direction would scale mean and SD equally and leave mean/SD fixed.
It rises for every responsive pair:

| pair | seed | mean/SD w=0 | mean/SD w=2 | frac>0 w=0 | frac>0 w=2 |
|---|---|---|---|---|---|
| 7ciq/7cir | s08 | 0.43 | 0.53 | 74% | 78% |
| 7ciq/7cir | s15 | 0.28 | 0.50 | 64% | 70% |
| 7ciq/7cir | s16 | **0.15** | **0.22** | 58% | **56%** |
| 7ciq/7dyn | s08 | 0.54 | 0.70 | 74% | 76% |
| 7ciq/7dyn | s15 | **1.01** | **1.26** | 80% | **94%** |
| 7ciq/7dyn | s16 | 0.58 | 0.73 | 76% | 84% |
| 4nny/4nnx (TRAIN) | s08/15/16 | 4.20 / 3.74 / 5.63 | 6.02 / 5.45 / 7.08 | 100% | 100% |
| 7s8f/7s8a (control) | s08/15/16 | -0.43 / -0.73 / -0.72 | -0.97 / -0.80 / -1.02 | 34/24/20% | 10/14/10% |
| 7s7e/7s7f (control) | s08/15/16 | -0.19 / -0.42 / -0.52 | -0.86 / -0.96 / -1.27 | 26/24/20% | 6/12/10% |
Guidance makes the per-sample direction MORE consistent, not just larger. It does this for the
controls' wrong direction as well (their mean/SD becomes more negative and their frac>0 drops to
6-14%), so coherence is not selective either.

## Direction, independent of magnitude -- the double-phosphorylation question
Measured as directional agreement and signal-to-noise rather than displacement size:
* **Unguided directional agreement: 7dyn 74/80/76% versus 7cir 74/64/58%.** 7dyn is at or above
  7cir at every seed and never drops below 74%.
* **Unguided signal-to-noise: 7dyn 0.54/1.01/0.58 versus 7cir 0.43/0.28/0.15.** 7cir's worst seed
  has mean/SD of 0.15, i.e. the per-sample sign is almost undetermined -- which is precisely the
  seed where the result failed.
* **Guidance improves 7dyn's direction and not 7cir's**: 7dyn gains +2/+14/+8 points of directional
  agreement, 7cir gains +4/+6 and LOSES 2 at its weak seed.
So the answer to the question as asked is **yes**: the doubly phosphorylated record has a
better-determined direction, and that is visible separately from magnitude. My earlier claim that
double phosphorylation "cannot be the explanation" was based on |dpred| and was wrong on this
point. What remains true from that analysis is only the narrower statement that 7cir's unsigned
divergence is LARGER -- which now reads as 7cir diverging more while agreeing less, i.e. its extra
divergence is off-axis.
n is 2 records and 3 seeds, so this is a consistent pattern, not an established law.

## Reconciling the recovery percentages
`recovered` is the mean signed projection divided by that pair's crystal displacement (rms_xtal):
0.337/1.843 = 18.3%, 0.560/2.314 = 24.2%, and so on. Every figure quoted in earlier reports is this
ABSOLUTE recovery at w=2, which includes whatever the unguided model already recovered. The
GUIDANCE-ATTRIBUTABLE share is smaller:

| pair | d_xtal | recovery at w=0 | recovery at w=2 | guidance-attributable |
|---|---|---|---|---|
| 7ciq/7cir | 1.843 | 6.8 / 5.4 / 2.8% | 18.3 / 16.4 / 8.4% | **11.4 / 11.0 / 5.6%** |
| 7ciq/7dyn | 2.314 | 7.2 / 10.0 / 7.1% | 16.3 / 24.2 / 19.4% | **9.1 / 14.2 / 12.2%** |
| 4nny/4nnx (TRAIN) | 1.698 | 51.7 / 52.3 / 54.7% | 71.8 / 78.7 / 78.5% | 20.1 / 26.4 / 23.9% |
Seeds in order s08 / s15 / s16. Future reports should quote the guidance-attributable column, or
both; the single number "8-24% of the crystal displacement" overstates what guidance contributes.

## Training exposure is not demonstrated memorisation
4nnx is pre-cutoff and recovers 52-55% of its displacement with NO guidance, 100% directional
agreement and mean/SD of 3.7-5.6. No post-cutoff pair is close. That is training EXPOSURE plus a
large unguided signal; it is not by itself evidence of memorisation, and two observations cut
against the crude version:
1. **Absolute accuracy does not track exposure.** Per-state peptide-CA RMSD: 7s7f 0.49-0.53 A and
   7s8a 0.77-0.99 A, both POST-cutoff, against 4nnx at 0.68-0.81 A. The most accurately predicted
   record in the set is post-cutoff. If the model had memorised coordinates, exposure should show
   up in accuracy first, and it does not.
2. **Exposure is shared by records that do NOT show the effect.** 3fqt/3fqu is also training data
   (released 2009-03-03).

**Pre-registered prediction, written before the 3fqu arm (job 3678551) reports:** if training
exposure alone produces a large unguided signed projection, 3fqu should recover a large fraction of
its 0.755 A displacement unguided -- say above 30%. If instead it recovers a post-cutoff-like
3-10%, then exposure is NOT sufficient and 4nnx is special for a reason still unidentified
(RESULT_why_4nnx_works_unexplained.md). 3fqt/3fqu is marginal rather than responsive, so this is
informative but not a matched comparison.

## Method note
Per-sample projections were taken by importing scripts/score_state_contrast.py and calling
score_pair, so the frame, groove atoms and statistic are the published ones by construction rather
than by a second implementation that could disagree.
