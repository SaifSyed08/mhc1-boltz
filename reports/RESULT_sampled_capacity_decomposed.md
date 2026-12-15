# Sampled evaluation of the capacity arms, decomposed -- `ft` beats `diff`
Jobs 3680107-10, 4nny/4nnx, 50 samples per record, through the same hydra pipeline as every
baseline arm. All four rc=1 (the chemistry row failed to print; the endpoints and the
coordinates are intact).

## PRIMARY: full-vector displacement error, sampled
| arm | RMSE | bias | sd |
|---|---|---|---|
| zero-motion (predict no change) | 1.698 | - | - |
| zeroshot (pretrained) | 1.019 | 0.841 | 0.575 |
| **ft (ordinary fine-tuning)** | **0.491** | 0.419 | 0.256 |
| diff (paired differential) | 0.504 | 0.383 | 0.327 |
| sham (permuted target) | 1.322 | 1.305 | 0.208 |

**`diff` does not beat `ft`.** The 0.189 A ladder advantage did not survive sampling. `diff`
has the lower bias (0.383 against 0.419) and the higher spread (0.327 against 0.256), and the
spread wins. This was pre-registered as a likely outcome before the arms reported
(`PLAN_finetune_track.md`, "the ladder may not predict the sampled result at all"): the ladder
is one denoising step, the sample is 200 chained steps, and the basin scan already showed the
attractor resists much larger perturbations than these weight changes.

## THE DECOMPOSITION: where `diff`'s per-state cost actually sits
With e_A = pred_A - truth_A and e_B = pred_B - truth_B in ONE common frame (both groove-aligned
to truth_A's chain-A CAs), m = (e_A+e_B)/2 is the shared error and d = (e_B-e_A)/2 the
differential. |e_A|^2+|e_B|^2 = 2|m|^2+2|d|^2 exactly, asserted per sample. Peptide CA only.

| arm | rmsA | rmsB | **shared m** | **diff d** | m_trans | m_resid |
|---|---|---|---|---|---|---|
| zeroshot | 0.690 | 0.758 | 0.538 | 0.502 | 0.230 | 0.481 |
| ft | 0.349 | 0.434 | **0.311** +/- .011 | **0.243** +/- .005 | 0.174 | 0.253 |
| diff | 0.450 | 0.500 | **0.407** +/- .014 | **0.247** +/- .007 | 0.194 | 0.353 |
| sham | 0.681 | 0.829 | 0.375 | 0.660 | 0.192 | 0.316 |

**The differential components are identical: 0.243 vs 0.247, inside 1 SE.** `diff` bought
nothing at all on the quantity it optimises, once sampled. The shared component is 0.096 A
worse (about 5 SE). So the answer to "are both states drifting together" is **yes, and that is
the entire cost**: `diff`'s whole per-state penalty is a shared drift, and it is not paid for.

## Groove-aligned vs peptide-self-aligned: shape, not sliding
Self-aligning each predicted peptide onto its own truth removes rigid misplacement and leaves
internal distortion. (`tests/test_differential_loss.py::M3` establishes that fitting on the
peptide destroys the displacement signal -- the right tool for isolating shape, the wrong one
for the loss.)

| arm | groove_A | internal_A | rigid_A | groove_B | internal_B | rigid_B |
|---|---|---|---|---|---|---|
| ft | 0.349 | 0.267 | 0.220 | 0.434 | 0.314 | 0.295 |
| diff | 0.450 | 0.333 | 0.292 | 0.500 | 0.386 | 0.312 |

`diff` is worse on both parts, and the split of the SHARED term settles the mechanism:
**m_resid +0.100 against m_trans +0.020, a factor of five.** The two states are not sliding
along the groove as a rigid unit -- they are **deforming the same way**. Shared conformational
distortion, not shared misplacement.

## PER-RESIDUE: the differential loss makes the two states' errors COMMON-MODE
cos is the angle between the two states' mean error vectors at that CA. +1 = both states wrong
in the same direction.

| res | ft \|e_A\| | diff \|e_A\| | ft cos | diff cos | d cos |
|---|---|---|---|---|---|
| 0 | 0.170 | 0.290 | +0.812 | +0.876 | +0.064 |
| 1 | 0.173 | 0.251 | +0.236 | +0.643 | +0.407 |
| 2 | 0.185 | 0.287 | +0.840 | +0.859 | +0.019 |
| **3 (phosphosite)** | 0.344 | 0.456 | **+0.072** | **+0.203** | +0.131 |
| 4 | 0.543 | 0.624 | +0.156 | +0.341 | +0.185 |
| 5 | 0.529 | 0.607 | +0.076 | +0.237 | +0.161 |
| 6 | 0.280 | 0.409 | +0.340 | +0.514 | +0.174 |
| 7 | 0.154 | 0.289 | +0.482 | +0.799 | +0.317 |
| 8 | 0.250 | 0.360 | +0.313 | +0.633 | +0.320 |

Two patterns, both at every one of the nine residues without exception:
1. `diff`'s error is **larger at every residue** (+0.07 to +0.14 A). The degradation is uniform,
   not localised to a region.
2. `diff`'s cosine is **higher at every residue**. Under the differential loss the two states'
   errors become more parallel.

**That is the mechanism.** The cheapest way to match a target DIFFERENCE is to move both
predictions in a correlated way, because common-mode error cancels in the difference and is
invisible to the differential endpoint. The loss found that route. It shows up as a larger
shared term, higher per-residue cosines, and no gain in d once sampled.

Worse, look at where it bites hardest: residues 3, 4, 5 -- **the phosphosite and its two
neighbours** -- are where `ft`'s cosines are LOWEST (+0.072, +0.156, +0.076), meaning that is
where the two states genuinely differ. `diff` raises the cosine there by +0.131 to +0.185. The
differential objective has made the errors more common-mode **at exactly the residues where the
states are supposed to diverge.**

## What `sham` looks like under the decomposition
`sham` is the ONLY arm whose differential is worse than the pretrained model (0.660 against
0.502, +0.158) -- while its shared term IMPROVED (0.375 against 0.538, -0.163). It damaged
precisely the quantity its permuted target corrupted and nothing else.

This is evidence for specificity that does not route through magnitude: an overshooting optimiser
degrades indiscriminately, whereas `sham` degraded selectively and improved the other half of
the budget. It is **not proof** -- the gradient-matched arm is still the control that settles it
(`RESULT_paired_ft_vs_diff_training_trace.md`), and `--diff-scale` now exists to run it.

## The chemistry column is NOT usable yet
All four arms "FAIL" at 47-63/100 intact, including the pretrained model at 52/100. Every
violation is marginal against the C-N window of 1.20-1.45 A: 1.15-1.18 (short) or 1.46 (long).
**That window has never been calibrated on these crystals.** The earlier calibration
(`--truth 7cir,7dyn,4nnx`) used `check_residue_bonds.py`, a different script with different
thresholds, and did not include 4nny. Until the 4nny and 4nnx crystals are measured against
this predicate, a 52/100 for the pretrained model is as likely to indict the check as the
model, and no chemistry comparison between these arms should be quoted.
