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

A differential-shaped loss with the wrong target makes the differential 0.91 A worse at high
sigma. **This is NOT yet evidence of specificity** -- see the retraction below. `sham` also
takes systematically larger optimiser steps, and overshooting a correct direction degrades an
endpoint just as a wrong direction does.

## RETRACTED: this does NOT establish specificity
An earlier version of this section argued that "step size cannot explain the SIGN: a larger
step along a correct gradient would improve the endpoint, not worsen it". **That is wrong.**
Overshooting along a correct direction passes the optimum and degrades the endpoint, so a
larger effective step CAN reverse an improvement. The sign does not separate "wrong target"
from "right target, too large a step".

And the arms are measurably NOT matched on step size. Gradient norms over the same steps
(`|g|` is `clip_grad_norm_`'s return, the PRE-clip total norm over `model.parameters()`):

| arm | median \|g\| | min | max |
|---|---|---|---|
| ft | 0.300 | 0.180 | 1.600 |
| diff | 1.730 | 0.830 | 7.250 |
| both | 1.870 | 0.830 | 7.250 |
| **sham** | **4.430** | 1.980 | **16.010** |

`sham`'s gradient norm is a median **2.07x** `diff`'s (step-by-step ratio range 0.39-5.98), and
it exceeds the 10.0 clip threshold on 2 of 15 logged steps where `diff` exceeds it on 1. The
two arms are in different step-size regimes, so the comparison as it stands confounds target
content with step magnitude.

**Per-step gradient matching cannot repair this**, and an earlier attempt here to do so was
worthless: `disp_err` at step N is a function of the weights, which depend on EVERY preceding
update, so matching `|g|` at step N does not match the trajectory that produced the weights.
(The "matched subset" first computed used `diff`'s full observed range 0.83-39.20, which
contains every `sham` value, so the "subset" was the whole set -- no control at all.)

### The control was run, and the matching works (job 3680234, `--diff-scale 0.35`)
| arm | median \|g\| | ratio to diff | steps above the 10.0 clip |
|---|---|---|---|
| diff | 1.730 | 1.00x | 1/15 |
| sham, unscaled | 4.430 | 2.56x | 2/15 |
| **sham, --diff-scale 0.35** | **1.760** | **1.02x** | **0/9 so far** |

The scale was also verified to be applied rather than assumed: predicted step-0 loss
0.7233 + 0.35 * 3.4959 = **1.9469**, observed **1.9469** exactly. So the two arms are now in the
same step-size regime and the comparison isolates the target rather than the magnitude. The
endpoints are not read until the arm finishes -- per-step matching at a single step was the
earlier mistake and the median over ~21 logged steps is the quantity that matters.

### What can still be said, as evidence rather than proof
Two observations that step size does not obviously explain, offered at that strength:
* At **step 20** the two norms match to 2% (`diff` 7.25, `sham` 7.41) and the endpoints diverge
  by 1.71 A (`diff` -0.245, `sham` +1.468).
* At **step 30** `sham`'s norm is LOWER than `diff`'s (3.35 against 5.39) and `sham` still
  degrades (+1.056) while `diff` improves (-0.164).
Both are single steps carrying cumulative history, so neither is a control. They are reasons to
run the scaled-sham arm rather than to abandon the design.

Separately, `sham`'s degradation does not track its instantaneous gradient norm -- step 10 has
the largest norm (16.01) and the SMALLEST degradation (+0.321), while step 30 has a small norm
(3.35) and a large degradation (+1.056). That is the pattern of steadily accumulating movement
toward a wrong target rather than of per-step overshoot, but it is equally consistent with
cumulative overshoot, so it decides nothing.

## `diff` and `both` are identical to four decimals
Every matched step, both regimes, identical means and identical standard errors. This is the
third independent confirmation that the phospho conditioning never left zero -- after the
step-0 loss identity and the step 10/20/30/40 identities -- and it settles that the mask factor
in this run is a null by construction, not a measurement.
