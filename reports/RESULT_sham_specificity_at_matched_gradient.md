# The sham's damage is not a step-size artifact: specificity established on the ladder
Job 3680234, `CAP_ARMS=sham CAP_DIFF_SCALE=0.35 CAP_TAG=_gm035`. The `diff_scale` multiplies the
differential branch so the sham's gradient magnitude matches `diff`'s, which was the confound
that made the original sham uninterpretable.

| arm | ladder sigma>=4 | vs zeroshot | median \|g\| | x diff |
|---|---|---|---|---|
| zeroshot | 1.559 | +0.000 | - | - |
| ft | 0.563 | -0.996 | 0.300 | 0.17x |
| **diff** | **0.374** | **-1.185** | **1.730** | **1.00x** |
| sham (unscaled) | 2.276 | +0.717 | 4.430 | 2.56x |
| **sham (gradient-matched)** | **2.269** | **+0.710** | **1.510** | **0.87x** |

**Cutting the sham's gradient by 2.93x changed its damage by 0.007 A.** At 0.87x `diff`'s
gradient magnitude -- slightly conservative, not merely comparable -- the sham still degrades the
displacement error by +0.710 A while `diff` improves it by -1.185 A. Clipping is not the
mechanism either: 1 of 23 logged steps exceeded the 10.0 clip, against 2 of 15 unscaled.

**So the differential loss's effect depends on the target being correct, not on the size of the
extra gradient.** This is the claim I retracted earlier for exactly this reason
(`RETRACTION`-grade note in `RESULT_paired_ft_vs_diff_training_trace.md`: overshooting can reverse
improvement, so a 2.56x gradient could not be distinguished from a wrong target). The control now
runs the other way and the claim is earned.

## Scope -- this is the ladder, not the primary endpoint
The ladder is a single denoised step at a fixed noise level. The project's primary endpoint is the
sampled ensemble, and the two have already disagreed once this session (the keyed/unkeyed
instrument split). **The gradient-matched sham has NOT been evaluated as a sampled ensemble.**
Until it is, this establishes specificity for the ladder diagnostic only.

The unscaled sham's sampled value was 1.322 unkeyed against zeroshot's 1.019, so it damages there
too -- but at 2.56x gradient, which is the confound. One sampled evaluation of
`sham_4nny-4nnx_s20261214_gm035` closes this properly and costs one job.

## Housekeeping
The job exited rc=1 from my own overwrite guard ("final.ckpt already exists. Set CAP_TAG=..."),
which fired on a repeat invocation AFTER the arm had finished. Training completed normally:
200 steps, `final.ckpt` 3.0 GB at 00:04, `trainlog.json` at 00:03, full ladder printed. The
non-zero exit is cosmetic here, but a guard that fires after the work is done rather than before
it will eventually mask a real failure, and it should fire only on entry.
