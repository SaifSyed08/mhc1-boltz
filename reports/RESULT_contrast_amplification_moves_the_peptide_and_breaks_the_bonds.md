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

---
# Follow-up: high-sigma window (job 3676377, guidance only where sigma >= 30; w = 2, 4, 8)

**Verdict: NEGATIVE against the success criteria fixed beforehand. The window keeps the
chemistry and loses the gain.**

| | w=0 (ref) | window w=2 | w=4 | w=8 |
|---|---|---|---|---|
| 7ciq/7cir recovered | 0.07 | 0.07 | 0.09 | 0.08 |
| 7ciq/7dyn recovered | 0.09 | 0.07 | 0.09 | 0.05 |
| 4nny/4nnx recovered | 0.53 | 0.52 | 0.51 | 0.51 |
| intact samples /400 | 142 | 131 | 120 | 144 |
| |dpred| resp/ctrl (ungated) | 2.41 | 2.17 | 2.03 | 1.94 |

* (a) post-cutoff gain survives: **FAIL**. Nothing moves relative to w=0, including the train pair.
* (b) intact samples near 36%: **PASS** (30-36%).
* (c) control ratio >= 2.0: **PASS at w=2,4, FAIL at w=8**.

Reading: the gain from amplification is produced at sigma < 30, which is also where the bonds
break. Guidance applied at high sigma is undone by the later steps, which pull the structure
back to the model's own distribution. The pilot's high-sigma difference is real but not
retained, so it cannot be turned into a structure by steering the early steps. I did not add
a mid-sigma band after seeing this: the pre-stated rule was "anything else is a negative", and
a band search would be tuning on the answer.

**Where this leaves training-free amplification:** a real post-cutoff state signal exists
(first evidence for families Boltz-1 never saw), it is dose-dependent, and every way of
turning it into a sample trades it for covalent damage. The model has the information but
not a representation that keeps geometry while using it. That is the case for teaching it:
the paired fine-tune in `PLAN_finetune_track.md`.
