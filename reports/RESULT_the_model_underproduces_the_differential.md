# The model under-produces the differential where it is large, and gets it right where it is zero
Cross-error matrix and sign verification, on arms already on disk. scripts/analysis/.

**SIGN CORRECTION FIRST. I reported that correcting the unmodified prediction moves it "away from"
the modified prediction. That is BACKWARDS. With P(a) = P + a(P - R), a = -1 returns R exactly and
a* = -2.07 passes THROUGH R and ends 0.612 A beyond it: the correction moves the unmodified
prediction TOWARD and PAST the modified one. Verified by scanning a rather than trusting the closed
form, with P(-1) == R to 0.00e+00 A.**

**The substantive finding: |D_A - D_B| / |xa - xb| is 0.13-0.16 for 7ciq/7dyn, 0.27-0.32 for
7ciq/7cir, 0.56-0.59 for 4nny/4nnx and 0.80-0.96 for the controls. The model produces nearly the
whole differential when the true differential is ~0, and a seventh to a half of it when the true
differential is 1.7-2.3 A. That single ratio is the defect a paired differential fine-tune exists to
fix, and it gives the objective a number to move.**

## The alpha scan that forced the sign correction (7ciq/7cir, seed 15, correcting D_A toward xa)
| alpha | error to crystal A | distance from P | distance from R |
|---|---|---|---|
| 0.00 | 1.620 | 0.000 | 0.572 |
| -1.00 | **1.264** | 0.572 | 0.000 |
| **-2.07 (a\*)** | **1.105** | 1.184 | 0.612 |
| -3.00 | 1.227 | 1.716 | 1.144 |
At a = -1 the "correction" is simply *using the modified prediction as the answer for the unmodified
crystal*, and it already beats the unmodified prediction by 0.356 A. The optimum is a further
extrapolation past it. The curve is flat near the optimum (1.105 at -2.07, 1.106 at -2.00, 1.132 at
-2.50), so the exact coefficient is not the finding; the direction is.

## Cross-error matrix, ensemble means (A)
| pair | seed | D_A -> xa | D_B -> xa | D_A -> xb | D_B -> xb | xa column | xb column |
|---|---|---|---|---|---|---|---|
| 7ciq/7cir | s08/15/16 | 1.718/1.620/1.744 | **1.365/1.264/1.376** | 2.456/2.383/2.378 | 2.117/2.070/2.078 | **SWAPPED by 0.35-0.37** | correct |
| 7ciq/7dyn | s08/15/16 | 1.718/1.620/1.744 | 1.840/1.801/1.895 | 1.008/1.101/0.837 | 0.822/0.870/0.697 | correct | correct |
| 4nny/4nnx | s08/15/16 | 0.519/0.457/0.477 | 1.333/1.186/1.236 | 1.344/1.493/1.478 | 0.576/0.642/0.573 | **correct by 0.73-0.81** | **correct by 0.77-0.91** |
| 7s8f/7s8a | s08/15/16 | 0.518/0.530/0.475 | 0.673/0.692/0.661 | 0.563/0.577/0.504 | 0.718/0.742/0.701 | correct | SWAPPED by 0.16-0.20 |
| 7s7e/7s7f | s08/15/16 | 0.431/0.440/0.457 | 0.364/0.377/0.378 | 0.431/0.438/0.440 | 0.370/0.383/0.370 | SWAPPED by 0.06-0.08 | correct |

* **For 7ciq/7cir, D_B is closer to BOTH crystals than D_A is.** It is not that the two predictions
  are swapped; it is that **7ciq's own prediction is the bad one** -- worse than 7cir's prediction on
  7ciq's own crystal, at every seed. This is the sharpest form of the "the unmodified state needs
  correcting" hypothesis and it is confirmed for this pairing.
* **For 7ciq/7dyn the ordering is correct both ways**, so the same 7ciq prediction is adequate
  relative to 7dyn and inadequate relative to 7cir. The difference is that 7cir's prediction is also
  poor in absolute terms (2.07-2.12 A), so both members of that pairing are badly placed.
* **4nny/4nnx discriminates strongly in both directions** (margins 0.73-0.91 A). It is the only pair
  where the model clearly knows which structure goes with which state -- and it is training data.
* The two controls each show a "SWAPPED" cell, but their crystals differ by 0.143-0.290 A, so those
  margins of 0.06-0.20 A are not interpretable as state confusion.

## The design number for a differential fine-tune
| pair | \|xa - xb\| | \|D_A - D_B\| | ratio produced |
|---|---|---|---|
| 7ciq/7dyn | 2.314 | 0.308-0.363 | **0.13-0.16** |
| 7ciq/7cir | 1.843 | 0.499-0.597 | **0.27-0.32** |
| 4nny/4nnx (TRAIN) | 1.698 | 0.952-1.010 | 0.56-0.59 |
| 7s8f/7s8a (control) | 0.290 | 0.232-0.277 | 0.80-0.95 |
| 7s7e/7s7f (control) | 0.143 | 0.124-0.136 | 0.87-0.96 |

**The model's differential is close to correct in magnitude exactly where the answer is "almost
nothing", and far too small where the answer is a real rearrangement.** Contrast guidance attacked
this by multiplying the differential at inference, which this project has now shown amplifies the
error along with the signal, because the differential's DIRECTION is wrong too (cos 0.09-0.25 for
7cir). A fine-tune can attack the direction and the magnitude together, because it can use the
paired crystals as supervision; guidance never could.

This also predicts which pairs a fine-tune should be able to help and in what order:
4nny/4nnx (ratio 0.56, direction already cos 0.92) is nearly solved and is the overfitting control;
7ciq/7dyn (0.14, cos 0.51-0.64) has the right direction and a missing magnitude, so it is the
cleanest real test; 7ciq/7cir (0.30, cos 0.09-0.25) needs both and may not be reachable.

## Limits
Ensemble means over 50 samples, 3 seeds, 5 pairs. 7cir and 7dyn share the partner 7ciq, so the
D_A column repeats and those rows are not independent. All values are peptide-CA only, in the
shared-groove frame; side-chain and backbone-atom differentials are not measured here.
