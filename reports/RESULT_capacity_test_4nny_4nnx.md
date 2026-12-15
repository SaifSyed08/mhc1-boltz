# Capacity test, 4nny/4nnx, 200 steps -- training-side result
Job 3679328, 7/7 arms rc=0, 0 failure lines. Seed 20261214. `final.ckpt` written for all 7.

## The three integrity gates, all passed
1. **`before` column identical across arms: 1.559 A, every arm.** It is the same pretrained
   model measured 7 times, so any spread would have been a bug. (It also matches job 3679318,
   a different job on a different GPU.)
2. **`zeroshot` change is exactly +0.000**, so the ladder is deterministic within a job.
3. **The accidental replicates agree.** `ft`/`mask`/`maskshift` are the same computation three
   times (the mask is a null -- see below): ladder 0.563 / 0.562 / 0.562. `diff`/`both` twice:
   0.374 / 0.374. **Replicate spread is 0.001 A.** That is the run's only error bar, and every
   effect below is 100x or more outside it.

## The fixed-sigma ladder (sigma >= 4, identical sigmas and noise for every arm)
| arm | after | change | rmsd_A | rmsd_B | ratio |
|---|---|---|---|---|---|
| zeroshot | 1.559 | +0.000 | 1.350 | 0.886 | 0.551 |
| ft | 0.563 | **-0.996** | 0.363 | 0.422 | 0.928 |
| mask | 0.562 | -0.997 | 0.362 | 0.422 | 0.928 |
| maskshift | 0.562 | -0.996 | 0.363 | 0.422 | 0.928 |
| diff | **0.374** | **-1.184** | 0.481 | 0.520 | 0.976 |
| both | 0.374 | -1.184 | 0.481 | 0.520 | 0.976 |
| sham | 2.276 | **+0.718** | 1.502 | 1.200 | 0.316 |

`diff - ft` = **-0.189 A** on the ladder, -0.161 A (2SE 0.053) on the per-step endpoint.
Additivity holds: `both-ft` -0.161 against `(mask-ft)+(diff-ft)` -0.162.

## THE FINDING THAT MATTERS: the differential is bought from the per-state accuracy
`diff` improves the differential and **degrades both individual states**, against `ft`:

| quantity | ft | diff | change |
|---|---|---|---|
| displacement error (the differential) | 0.563 | 0.374 | **-0.189 A (better)** |
| rmsd_A (unmodified state) | 0.363 | 0.481 | **+0.118 A (worse)** |
| rmsd_B (phosphorylated state) | 0.422 | 0.520 | **+0.098 A (worse)** |

The trade is close to one for one: roughly 0.19 A of differential for 0.12 + 0.10 A of
per-state accuracy. Both moves are ~100x the 0.001 A replicate spread, so neither is noise.

This is the reason per-state RMSD is a co-primary endpoint and not a diagnostic. On the
differential alone `diff` is the clear winner; counting both, it has **moved error from
between the states into each state**. Whether that is a good trade is a judgement about the
application, not a fact the numbers settle -- and the same pattern already appeared in the
guidance track, where displacement was bought with chemistry
(`RESULT_displacement_is_bought_with_chemistry.md`). Different currency, same shape.

## The mask factor: a null, and now a QUANTIFIED one
`mask - ft` = -0.001 A, inside the 0.001 A replicate spread. `maskshift - mask` = 0.000. The
report's specificity guard fires ("shifted mask is no worse than the real one"), and **that
warning is vacuous here**: it compares two arms that both did nothing. It should not be read as
evidence against mask specificity.

Measured from the checkpoints (`conditioning_norms.py`, 711 attached parameters):

| arm | w_s \|W\| | ref (s_init.weight) | ratio | max\|w\| |
|---|---|---|---|---|
| mask | 1.547e-02 | 1.664e+02 | 9.3e-05 | 1.507e-03 |
| maskshift | 1.284e-02 | 1.664e+02 | 7.7e-05 | 1.261e-03 |
| both | 6.019e-03 | 1.664e+02 | 3.6e-05 | 6.983e-04 |

**The conditioning is NOT stuck and nothing is unregistered.** Gradient reaches it (the weights
left zero), the parameters are in `model.parameters()` and the optimiser, there is no freezing
in the trainer, and the gradient path is open -- Boltz gates it on
`self.training and self.structure_prediction_training` (model.py:273, wrapping exactly the
`input_embedder` and `rel_pos` calls the hooks attach to), and the trainer calls `model.train()`
with that flag defaulting True.

The limit is the step ceiling. Adam's per-element step is ~lr regardless of gradient scale, so
200 steps at lr=1e-5 cannot move any weight past **2.0e-3**. `mask` reached **1.507e-3 = 75% of
that ceiling**, nearly monotonically. The conditioning is travelling about as fast as it can
and the destination is still ~4 orders of magnitude below the layer it feeds.

Required rate for parity, scaling |W| linearly in lr:
* ratio 1e-3 -> cond_lr ~ 1.1e-04
* ratio 1e-2 -> cond_lr ~ 1.1e-03
* ratio 1e-1 -> cond_lr ~ 1.1e-02

So the mask is **untested at this learning rate**, not refuted. The re-run is two arms
(`mask`, `maskshift`) with `CAP_COND_LR` in [1e-4, 1e-3].

## What this is NOT
* Not generalisation: one pair, trained and measured on it, and 4nny/4nnx is **pre-cutoff** --
  inside Boltz-1's training data.
* Not a sampled result: single denoising steps. The basin scan says the attractor survives much
  larger perturbations than these weight changes, so a denoiser gain need not move it. Jobs
  3680107-10 test that.
* Not specificity: `sham`'s collapse (+0.718 ladder, ratio 0.316) is confounded by step size --
  its gradient norm is a median 2.07x `diff`'s. See
  `RESULT_paired_ft_vs_diff_training_trace.md`.
* Not chemistry: nothing here would see a broken bond.
