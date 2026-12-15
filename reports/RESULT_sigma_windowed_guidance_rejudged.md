# Re-judging the sigma-windowed guidance arms on the primary endpoint
The ladder result (`RESULT_the_differential_is_lost_at_high_noise.md`) says the differential is
intact at low noise and lost at high noise. That suggested a sharp hypothesis: guidance applied
only at HIGH sigma should help, and guidance at low sigma can only hurt, because the model
already reproduces 97% of the differential there and anything pushed in is error.

The ledger had already recorded a high-sigma window (sigma >= 30) as "keeps chemistry (30-36%)
and loses the gain" -- but "the gain" there was the RECOVERY metric, the endpoint now known to
be blind to error orthogonal to the displacement. So the verdict deserved re-testing against
displacement error. The arms (`ctwin_w2`, `ctwin_w4`, `ctwin_w8`) were still on disk.

## Full-vector displacement RMSE (A)
| arm | 7ciq/7cir (zero 1.843) | 7ciq/7dyn (zero 2.314) |
|---|---|---|
| bp_r0 -- unguided | 1.913 WORSE | **2.236 better** |
| ctwin_w2 -- window, w=2 | 1.966 WORSE | 2.292 better |
| ctwin_w4 -- window, w=4 | 1.962 WORSE | 2.270 better |
| ctwin_w8 -- window, w=8 | 2.058 WORSE | 2.433 WORSE |
| bp_r2 -- full range, w=2 | 2.293 WORSE | 2.285 better |

## The hypothesis is refuted
**Windowed guidance is worse than not guiding, on both pairs.** On 7dyn the unguided arm is the
best of the five (2.236) and every windowed arm is worse (2.270-2.292). On 7cir every arm loses
to predicting no motion, and the windowed arms (1.962-1.966) are worse than unguided (1.913).
At w=8 the window is worse than zero-motion on both pairs.

The one thing windowing does achieve: it **limits the damage**. On 7cir, full-range w=2 costs
2.293 while the window costs 1.962 -- confining guidance to high sigma avoids about a third of
the harm. That is consistent with "low-sigma guidance is pure error" and inconsistent with
"high-sigma guidance is the missing piece". Both halves of the hypothesis were wrong in the
same direction: not pushing is better than pushing, everywhere.

## Why this was still worth checking
Every direction retired before the endpoint reordering was retired on the recovery metric, so
each one deserves asking whether the verdict survives the better measurement. Here it does, and
it cost two minutes against dumps already on disk rather than a new run. **Guidance is now dead
on the primary endpoint in all three forms tested: full-range, high-sigma windowed, and at
every weight from 2 to 8.**

What the ladder finding implies is therefore NOT a guidance schedule. It is that the fix has to
change what the model does at high sigma -- which is a training intervention, not an inference
one, and is what the capacity test is testing.
