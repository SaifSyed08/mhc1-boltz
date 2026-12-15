# Proposal: predict state A, then re-noise and denoise into state B
Follows directly from `RESULT_the_differential_is_lost_at_high_noise.md`. Written before any
implementation so the predicted numbers can be checked against the measured ones.

## The observation it rests on
The model reproduces the experimental differential almost exactly when the input is only
lightly noised, and loses it as the noise grows:

    sigma   0.5    1.0    2.0    4.0    8.0    16     32     64
    ratio  0.973  0.937  0.804  0.770  0.636  0.403  0.579  0.365

A full 200-step trajectory produces 0.56-0.59 of the differential for 4nny/4nnx, which is the
sigma 16-32 figure, not the sigma 2 figure. The trajectory commits to a layout at high noise
and the low-noise steps refine it.

## The proposal
Two stages, both at inference, no training and no score modification:
1. Sample state A (unphosphorylated) normally -- the full trajectory, unguided.
2. **Re-noise A's own prediction to a modest sigma (2-4) and denoise it conditioned on B.**

The model then produces B from a starting point that is structurally close to A, at a noise
level where it demonstrably knows what phosphorylation does.

## Why it should help the quantity we care about
The endpoint is the DIFFERENTIAL error, `||(B_pred - A_pred) - (B_true - A_true)||`, not the
absolute accuracy of either state. Errors common to both predictions cancel in that difference.
Independent trajectories for A and B share only their conditioning; a B derived from A's own
output shares A's entire structural error, so that error cancels.

This is a strictly stronger coupling than matched noise (`keyed_noise`), which shares the noise
FIELD between two otherwise independent trajectories and was measured to shrink the paired
estimator's spread 2-8x. That addressed variance. The under-production is a BIAS -- a ratio of
0.56, not a noisy 1.0 -- and sharing the starting structure is the version of the idea that
could move a bias.

## Predictions, written down now
* **Differential ratio 0.75-0.85** at a re-noise sigma of 2, against 0.56-0.59 for the full
  trajectory. Direct from the ladder, assuming a prediction re-noised to sigma 2 behaves like
  the truth re-noised to sigma 2.
* **Displacement error roughly halved** on 4nny/4nnx: ~0.5 A against the measured 0.94, if the
  ratio lands as above and the orthogonal component does not grow.
* **Absolute per-state RMSD should NOT improve**, and may worsen slightly for B, since B
  inherits A's error. An improvement in both would be a reason to suspect the measurement.
* **Chemistry should be preserved**, because nothing modifies the score -- this is ordinary
  denoising from an unusual starting point. If validity drops, the re-noised structure is off
  the model's manifold and the sigma is too low.

## The way it could fail, stated first
The ladder noises the TRUE structure. A predicted A is wrong in a STRUCTURED way (~0.9 A, not
isotropic), and re-noising to sigma 2 may not wash that out: the model could denoise straight
back to A's own error rather than toward B. If so the ratio stays near 0.56 and the idea is
dead. That is the experiment, and it is one evaluation run -- no training.

A second failure mode: at sigma 2 the trajectory has only ~11% of its steps left (the Karras
schedule puts 33.5% below 0.5 and 11% in 0.5-2), so there may be too little remaining
trajectory to move the peptide as far as the differential requires. The fix would be a higher
re-noise sigma, which trades back toward the regime where the differential is lost -- so there
may be a window, or there may be none, and the sigma scan IS the experiment.

## Cost
One new sampler entry point that starts from a supplied structure at a supplied sigma, plus a
scan over re-noise sigma in {1, 2, 4, 8}. No training. Evaluated with the same displacement
error, per-state RMSD and chemistry columns as everything else, on 4nny/4nnx (pre-cutoff, the
family that works) and then on the post-cutoff pairs.

## Status
NOT IMPLEMENTED. Queued behind the capacity test. Recorded now so the predictions above are
on the record before the measurement.
