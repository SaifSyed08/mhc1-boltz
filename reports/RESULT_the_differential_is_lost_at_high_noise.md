# The model knows the differential and loses it in the noise
Fixed-sigma ladder on 4nny/4nnx, pretrained weights, identical noise at every rung
(job 3679318). This is the `before` column every capacity-test arm starts from.

| sigma | disp_err (A) | peptide rmsd A | peptide rmsd B | differential ratio | cos |
|---|---|---|---|---|---|
| 0.5 | 0.318 | 0.359 | 0.420 | **0.973** | +0.991 |
| 1 | 0.467 | 0.434 | 0.490 | **0.937** | +0.981 |
| 2 | 0.814 | 0.670 | 0.618 | 0.804 | +0.951 |
| 4 | 0.926 | 1.038 | 0.889 | 0.770 | +0.935 |
| 8 | 1.428 | 1.342 | 0.843 | 0.636 | +0.819 |
| 16 | 1.907 | 1.582 | 0.779 | 0.403 | +0.639 |
| 32 | 1.520 | 1.263 | 0.886 | 0.579 | +0.798 |
| 64 | 2.011 | 1.526 | 1.034 | **0.365** | +0.566 |

(zero-motion baseline 2.371 A throughout; every rung beats it.)

## What this says
**The differential ratio falls monotonically with noise, from 0.97 to 0.37.** Handed a
nearly-correct structure the model reproduces 97% of the experimental displacement with a
cosine of +0.99 -- it is not missing the representation. What it cannot do is recover that
displacement from a high-noise state.

**The high-noise rungs reproduce the sampled ensemble's number.** The 200-step sampled
ensemble produces 0.56-0.59 of the 4nnx differential
(`RESULT_the_model_underproduces_the_differential.md`). The ladder gives 0.40-0.58 at
sigma 16-32 and 0.37 at 64. The ensemble's under-production is not an averaging artefact: it
is the high-sigma behaviour, which the trajectory spends 48.5% of its steps in (sigma >= 4)
and 15% above 64.

**This relocates the problem.** "Boltz-1 cannot represent phospho-dependent conformations" is
wrong -- at sigma 0.5 it represents them almost exactly. The correct statement is that the
differential is not recoverable from the noise levels where the backbone's global arrangement
is decided, and the later low-noise steps refine a layout that is already wrong. Anything that
only improves the low-sigma regime is polishing a decided answer.

**Consequence for the fine-tune.** An arm that improves the sigma 0.5-2 rungs has done nothing
useful; those are already at 0.94-0.97. The rungs that matter are sigma >= 8, and that is why
the reported band is sigma >= 4 rather than a ladder average. If paired differential
fine-tuning works, it works at sigma 16-64 or not at all.

**One asymmetry worth noting.** At every rung from 8 up, the PHOSPHORYLATED state is predicted
better than the unmodified one (rmsd B 0.78-1.03 against rmsd A 1.26-1.58). The same asymmetry
appeared in the cross-error matrix for 7ciq/7cir, where D_B was closer to BOTH crystals than
D_A was. Twice now the unmodified member is the worse prediction, which is the opposite of the
intuition that the phosphate is the hard part.

## Caveats
* One pair (4nny/4nnx), one noise draw per rung, one set of weights. The rungs are not
  independent measurements of a population; they are one trajectory through noise.
* The non-monotonic step at sigma 32 (ratio 0.579, above both 16 and 64) is within what a
  single noise draw can produce and should not be read as structure.
* sigma 64-160 is not probed; see PLAN_finetune_track.md for why and what it costs.

## A two-step probe, and why its shape is more interesting than its size
The smoke run trained `both` (mask + differential loss) for TWO steps at lr=1e-5 and measured
the same ladder either side:

| sigma | disp_err change | ratio |
|---|---|---|
| 0.5 | +0.000 | 0.973 -> 0.975 |
| 1 | -0.002 | 0.937 -> 0.941 |
| 2 | -0.003 | 0.804 -> 0.808 |
| 4 | -0.024 | 0.770 -> 0.782 |
| 8 | -0.071 | 0.636 -> 0.709 |
| 16 | **-0.179** | 0.403 -> 0.493 |
| 32 | **-0.172** | 0.579 -> 0.693 |
| 64 | **-0.202** | 0.365 -> 0.485 |

Band sigma >= 4: **1.559 -> 1.429 A (-0.130)**. Band sigma < 4: **0.533 -> 0.531 A (-0.002)**.

**The low-sigma rungs are the internal null and they held to three decimals.** That is what
makes this readable. Had the two ladders differed by RNG drift, dropout masks or any other
per-pass randomness, every rung would wobble; instead the already-near-perfect rungs are
stationary while the high-noise rungs move 0.17-0.20 A, monotonically with sigma. The
improvement is where the diagnosis above says the deficit is.

### What this does NOT show
* **No control.** This is `both` alone. Two steps of ANY objective -- the plain structure loss
  included -- might do the same thing, and `ft` is exactly the arm that would say so. Nothing
  here attributes the gain to the phospho mask or to the paired differential loss. That is the
  entire purpose of the 2x2 and it has not been run yet.
* **Two steps.** A 0.13 A band improvement from two steps at lr=1e-5 says the model is very
  plastic in this regime. That cuts both ways: 200 steps may overfit the pair hard, which is
  what a capacity test wants to see, or destabilise.
* **One pair, one seed, one arm.** The ladder is one trajectory through noise.

Treat this as a reason the full array is worth running, not as a result from it.

## CORRECTION to the coverage figures (made after the ladder was already reported)
An earlier version of `PLAN_finetune_track.md` stated that the ladder (sigma 0.5-64) "probes
85% of the trajectory's steps" and that the reported band (sigma >= 4) "covers 48.5%". **Both
numbers are wrong.** They were computed from sigma_max = 160 without applying `sigma_data = 16`,
so the whole schedule was understated by a factor of 16. The sampler's sigmas actually run from
**2560** down to 0.0064.

The error was caught by cross-checking against a `[basin]` banner already in the logs, which
records frac=0.5 -> sigma=54.560; the corrected schedule reproduces that exactly, the old one
could not.

| | claimed | **actual** |
|---|---|---|
| ladder band 0.5-64 covers | 85% of steps | **35%** |
| reported band sigma >= 4 covers | 48.5% of steps | **23%** |
| steps ABOVE sigma 64, unprobed | 15% | **48.5%** |

**Half the sampling trajectory sits above sigma 64 and the ladder never looks there.** That is
the first half of the trajectory, where the global layout is set -- exactly the region this
report argues the error is committed in. The ladder therefore supports the claim "the
differential degrades with noise across 0.5-64" and does NOT establish what happens in the
region it does not measure.

### What the correction reveals: a train/sample sigma mismatch
Training draws sigma from `sigma_data * exp(N(-1.2, 1.5))`, so the fraction of training draws
above each level is:

    sigma     4        16       64      330     2560
    training  54.94%   21.19%   4.23%   0.24%   0.00%

(These are the computed values. An earlier draft of this paragraph carried 63 / 28 / 5.3 /
0.09, which I wrote from estimate in the same breath as running the calculation that printed
the correct ones -- the identical error this report's own CORRECTION section is about. Fixed
here rather than quietly.)

So the model is trained almost entirely below sigma 64 (95.77% of draws) while the sampler
spends **48.5% of its steps above it**. The high-sigma steps are the least-trained part of the
trajectory and the part the ladder does not probe, and they are the steps that set the layout
the rest of the run refines. Whether that mismatch matters is not established here -- it is
normal for EDM samplers, because high-sigma outputs are close to the dataset mean and are
"easy" -- but it is the obvious next thing to measure, and `basin_f*` arms starting at
frac 0.0-0.3 (sigma 2560-330) already exist on disk to measure it with.
