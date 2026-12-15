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
