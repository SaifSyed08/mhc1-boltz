# Contrast amplification (job 3676167, w = 0, 1, 2, 4; 50 samples; 8 guided records)

**Verdict: amplification moves the peptide the right way on both post-cutoff responsive
pairs, dose-dependently, and destroys covalent geometry as it does so. Two of the four
failure criteria written into the job beforehand are met. No recovery claim stands.**

## Ungated (every sample), mean signed projection onto the crystal displacement, Angstrom
| pair | seen | w=0 | w=1 | w=2 | w=4 |
|---|---|---|---|---|---|
| 7ciq/7cir (responsive) | post | 0.131 (7%) | 0.370 (20%) | 0.438 (24%) | 0.273 (15%) |
| 7ciq/7dyn (responsive) | post | 0.200 (9%) | 0.266 (12%) | 0.321 (14%) | 0.542 (23%) |
| 4nny/4nnx (responsive) | **train** | 0.898 (53%) | 1.141 | 1.221 | 1.272 (75%) |
| 3fqt/3fqu (marginal) | train | 0.031 | 0.006 | -0.038 | -0.110 |

Percentages are `recovered` (fraction of the crystal displacement). The post-cutoff pairs
roughly triple (7ciq/7cir peaks at w=2 and falls at w=4; 7ciq/7dyn keeps rising).

## Specificity: degrades with w
`|dpred|` responsive / control: **2.41 -> 2.31 -> 2.12 -> 1.83**. The post-cutoff
controls 7s7e/7s7f and 7s8f/7s8a move AWAY from the phospho direction as w rises
(projection -0.022 -> -0.169, and -0.024 -> -0.090). The projection is onto a tiny
crystal direction so the sign is not a recovery figure, but it is motion in controls
that should stay still.

## Chemistry: collapses with w (the decisive column)
Chemically intact samples out of 400: **w=0 142 (36%), w=1 56 (14%), w=2 32 (8%), w=4 25 (6%)**.
Worst examples at w=4: C-N peptide bonds of 0.64 and 2.04 A. Guidance drives backbone
bonds at the modified residue out of range, which is exactly the defect already known to
sit there (30% vs 5%), made much worse.

## Gated (both members intact)
Counts fall to 2-11 pairs per cell at w>=1 and 7ciq/7dyn has no valid pair at any w, so the
gated table has no power. It cannot be used to claim anything, in either direction.

## Against the pre-registered failure criteria
* w0 differs from typing_off: **not met** (inert to float tolerance).
* controls start moving: **met** (7s7e/7s7f, 7s8f/7s8a; ratio 2.41 -> 1.83).
* validity falls as w rises: **met**, strongly.
* only the train pair improves: **not met** (both post-cutoff pairs improve, ungated).

## What this does and does not show
Shows: the same-x_t difference carries real, post-cutoff, dose-dependent information about
the phospho-induced displacement. That is the first evidence that Boltz-1 contains a usable
state signal for families it was NOT trained on.
Does not show: a usable structure. The extra displacement comes with broken bonds, and
the samples that carry it are the invalid ones.

## Coverage
4no2 and 5ieh are not guided (guard refuses; the unmodified partner resolves atoms the
phospho record lacks). 4no5/4no3 excluded earlier (coupling 0.913).

## Next (exploratory, labelled so)
The pilot put the signal at sigma > ~100 and ~0 below sigma 1. If guidance is applied only at
HIGH sigma, the low-sigma steps are free to re-impose bond geometry. `scripts/ls6_contrast_window.slurm`
guides only where sigma >= 30, at w = 2, 4, 8. Success requires the post-cutoff gain to survive
AND intact samples to stay near the w=0 level (~36%).
