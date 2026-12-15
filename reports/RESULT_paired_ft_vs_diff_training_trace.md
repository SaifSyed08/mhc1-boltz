# diff vs ft, paired step by step -- and why most of this is circular
Job 3679328, tasks 1 (`ft`) and 3 (`diff`). The two arms draw the SAME sigma from the SAME
seeded stream at every step and receive the SAME keyed noise, so each step is a matched pair
differing only in the objective. 13 logged steps so far.

| step | sigma | ft disp_err | diff disp_err | delta |
|---|---|---|---|---|
| 0 | 0.172 | 0.120 | 0.120 | +0.000 |
| 1 | 54.932 | 1.923 | 1.924 | +0.001 |
| 10 | 5.639 | 1.265 | 1.067 | -0.198 |
| 20 | 38.182 | 1.275 | 1.030 | -0.245 |
| 30 | 4.420 | 0.954 | 0.790 | -0.164 |
| 40 | 0.644 | 0.395 | 0.341 | -0.054 |
| 50 | 7.825 | 1.040 | 0.676 | -0.364 |
| 60 | 0.683 | 0.398 | 0.359 | -0.039 |
| 70 | 2.882 | 0.677 | 0.563 | -0.114 |
| 80 | 34.562 | 0.891 | 0.590 | -0.301 |
| 90 | 0.769 | 0.470 | 0.360 | -0.110 |
| 100 | 1.894 | 0.563 | 0.411 | -0.152 |
| 110 | 0.776 | 0.447 | 0.353 | -0.094 |

    sigma >= 4 : n=6  mean delta -0.2118 A  SE 0.0516   (4.1 SE below zero)
    sigma <  4 : n=7  mean delta -0.0804 A  SE 0.0196   (4.1 SE below zero)

Steps 0 and 1 are +0.000 and +0.001, before training has taken effect -- which is the paired
design verifying itself.

## MOST OF THIS IS CIRCULAR, AND THE CIRCULARITY IS THE HEADLINE
The differential loss is

    L_diff = || (D_P - D_NP) - (x*_P - x*_NP) ||^2 / |S|

and the endpoint is

    disp_err = rms( (d_p - d_np) - (xb - xa) )   over peptide atoms

**These are the same quantity.** "The arm that minimises L_diff has a lower disp_err" is a
report that gradient descent reduced its own objective on its own training pair. It confirms
the loss is wired up, the optimiser steps, and the measurement agrees with the thing being
optimised. It is NOT evidence that the method works, and the same circularity applies to the
fixed-sigma ladder, which measures the same disp_err on the same pair.

## What is NOT circular, and is the actual finding
**`ft` has access to the same ground truth and does not close the gap.** Boltz's structure loss
targets BOTH crystal structures -- `compute_loss` is called on 4nny with 4nny's coordinates and
on 4nnx with 4nnx's. Everything needed to reproduce the differential is in `ft`'s objective
already; the differential is just a difference of two things it is being fitted to. If plain
fine-tuning on this pair could learn the state difference, `ft` would show it.

It does not, or shows much less: at sigma >= 4 the gap is **0.21 A, 4.1 SE**. So the paired
objective supplies something the per-structure objective does not, even with identical data,
identical noise, identical sigma, identical steps and identical weights at initialisation.
That comparison is the reason `ft` is in the design.

## What this still does not establish
* **Not generalisation.** One pair, trained on and measured on. 4nny/4nnx is also a PRE-CUTOFF
  pair, in Boltz-1's training data.
* **Not a sampled result.** These are single denoising steps. The basin scan shows the sampled
  attractor is robust to large perturbations, so a denoiser change need not move it. The
  sampled evaluation with its chemistry column is the result; this is a training trace.
* **Nothing about the mask.** `mask` and `maskshift` remain bit-identical to `ft` -- the
  conditioning has not left zero at lr=1e-5 (see PLAN_finetune_track.md).
* **Nothing about chemistry.** disp_err can be improved by breaking bonds
  (`RESULT_displacement_is_bought_with_chemistry.md`), and nothing in this trace would show it.

## The specificity control, on the same matched steps
`sham` carries the same structure loss and the same differential term, but its target
differential is PERMUTED across peptide atoms -- the same displacement vectors, the same
magnitudes, assigned to the wrong atoms. Mean delta against `ft` on the same 13 matched steps:

| regime | diff | both | **sham** |
|---|---|---|---|
| sigma >= 4 (n=6) | -0.2118 (SE 0.0516) | -0.2118 | **+0.9072 (SE 0.2427)** |
| sigma < 4 (n=7) | -0.0804 (SE 0.0196) | -0.0804 | **+0.5390 (SE 0.1710)** |

**A differential-shaped loss with the wrong target does not merely fail to help -- it makes the
differential 0.91 A WORSE at high sigma.** So the gain from `diff` is attributable to the
CONTENT of the target, not to the FORM of the objective or to spending gradient on these
coordinates. That is the question the sham arm exists to answer, and it answers it cleanly in
the direction that supports the method.

This is the one part of the training trace that is not circular in the way the rest is. The
circularity is "optimising X improves X"; it applies to `diff` and to `sham` equally, and yet
they move in OPPOSITE directions on the same measurement. Only the target differs.

**One honest qualifier.** `sham`'s loss is far larger (3.4959 against 0.0048 at step 0), so it
takes larger effective steps, and some of its degradation may be step size rather than
direction. Step size cannot explain the SIGN: a larger step along a correct gradient would
improve the endpoint, not worsen it by 0.91 A. The control is sound on direction and should not
be quoted on magnitude.

## `diff` and `both` are identical to four decimals
Every matched step, both regimes, identical means and identical standard errors. This is the
third independent confirmation that the phospho conditioning never left zero -- after the
step-0 loss identity and the step 10/20/30/40 identities -- and it settles that the mask factor
in this run is a null by construction, not a measurement.
