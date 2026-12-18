# RESULT: Boltz reproduces the receptor×modification interaction geometrically, at ~47% amplitude

Date: 2026-12-18. Author: saifsyed08.
`scripts/analysis/pvipr_factorial.py` on the existing 650 samples (job 3691074,
pretrained `zeroshot_4nny-4nnx_s20261214`, keyed noise). No new GPU compute.
References: `data/processed/pvipr_reference_states.json`, each record scored against
**its own** deposit. Groove offset chosen **by fit**: +1 at 0.000 Å, next best 3.809 Å;
self-check (1ogt truth vs its own altloc A) 0.000 Å.

## The primary answer

Experimental and predicted modification-induced displacement, as 9×3 Cα vector fields
measured identically in crystals and predictions. `cos` is directional agreement,
`mag` = ‖pred‖/‖exp‖.

| subtype | mod | ‖exp‖ | ‖pred‖ | cos | mag |
|---|---|---|---|---|---|
| B\*2709 | mono | 4.76 | 3.16 | **+0.843** | 0.66 |
| B\*2705 | mono | 1.04 | 0.98 | **+0.027** | 0.93 |
| B\*2705 | di | 4.67 | 3.86 | **+0.944** | 0.83 |
| B\*2709 | di | 4.80 | 3.45 | **+0.929** | 0.72 |

**The interaction itself** — (B\*2709 response) − (B\*2705 response):

| mod | ‖exp‖ | ‖pred‖ | cos | mag |
|---|---|---|---|---|
| **mono** | **4.97** | **2.34** | **+0.905** | **0.47** |
| di | 0.82 | 0.49 | −0.370 | 0.60 |

**Yes — the model reproduces the mono-citrullination interaction geometrically.** It
gets the direction nearly right (cos +0.905 on a 27-dimensional field; a random
direction gives RMS cos = 1/√27 = 0.192) and about **half the amplitude**. This is the
cell Beltrami 2008 singles out, and it is recovered as a *direction in space*, not
merely as a nearest-state label.

The di-CIR row is **not** a failure: the experimental interaction there is 0.82 Å — the
two subtypes converge at di-CIR — so the cosine is computed on a near-null vector and
carries no information. The model correspondingly produces a small interaction (0.49).

**B\*2705 mono (cos +0.027) needs care.** The experiment barely moves (1.04 Å) and the
model moves about as far (0.98 Å) in an essentially random direction. The honest
reading is that the model gets the right *amount* of non-response but has no
directional content where there is almost nothing to recover. It is not evidence that
the model predicts the small real motion.

## Every prediction against its own experimental structure

| pdb | subtype | mod | min→own | mean→own | min→own altloc B | valid/50 |
|---|---|---|---|---|---|---|
| 3b6s | 2705 | mono | **0.197** | 0.531 | – | 13 |
| 1of2 | 2709 | unmod | 0.218 | 0.358 | – | 40 |
| 5ib4 | 2705 | unmod | 0.242 | 0.351 | 1.497 | 39 |
| 5ib3 | 2705 | unmod | 0.246 | 0.369 | 1.580 | 39 |
| 1ogt | 2705 | unmod | 0.271 | 0.402 | 1.582 | 39 |
| 5deg | 27:06 | unmod | 0.339 | 0.561 | 1.248 | 33 |
| 5ib5 | 2709 | unmod | 0.364 | 0.505 | – | 40 |
| 3dtx | 2705 | di | 0.384 | 0.729 | – | 3 |
| 3hcv | 2709 | di | 0.451 | 0.860 | – | 2 |
| 3b3i | 2709 | mono | 0.509 | 1.017 | – | 7 |
| 5def | 27:04 | unmod | 0.513 | 1.036 | – | 25 |
| **5ib1** | 2705 | unmod | **1.619** | 1.772 | – | 39 |
| **5ib2** | 2705 | unmod | **1.623** | 1.765 | – | 39 |

Eleven of thirteen records are recovered to ≤0.51 Å by at least one sample. **The
failure is 5ib1 and 5ib2 alone**, which the model never approaches. Note the
validity cost: the citrullinated records that carry the interaction have only 2–13 of
50 physically valid samples.

## Bimodality: WITHDRAWN

The previous report called three citrullinated records bimodal. Inspecting the
continuous distribution of Δ = rmsd(S1) − rmsd(S2) shows that was an artefact of
thresholding at zero:

| pdb | mod | q05 | q50 | q95 | frac<0 | largest gap |
|---|---|---|---|---|---|---|
| 3b3i | mono | −0.71 | +0.11 | +0.78 | 0.42 | 10% of range |
| 3hcv | di | −0.74 | +0.45 | +0.79 | 0.16 | 19% |
| 3dtx | di | −0.70 | +0.61 | +0.89 | 0.08 | 34% |
| 1ogt / 5ib1–4 / 1of2 / 5ib5 | unmod | −1.45 | −1.37 | −1.27 | 1.00 | 28% |

The citrullinated ensembles are **broad and continuous**, not two discrete modes; the
unmodified ones are extremely tight (q05→q95 spans 0.18 Å). **Citrullination broadens
the ensemble and shifts its centre; it does not create a second mode.** The bimodality
claim is withdrawn.

## Corrections carried in

- **5DEF is B\*27:04 and 5DEG is B\*27:06.** They *are* B27 subtypes; my earlier
  statement that they are not was wrong. Excluding them from the **two-subtype**
  factorial remains correct — the 05/09 contrast is what isolates residue 116 — and
  they are retained above as additional-allele context.
- **The omitted experimental condition is real.** 5IB3 binds Cu²⁺ and 5IB4 binds Ni²⁺
  **directly to peptide His8 NE2, at 2.02 Å and 2.14 Å**; 5IB5 binds Cu²⁺ at 2.02 Å.
  5IB1 and 5IB2 have no metal, and 1ogt/1of2 carry only a Mn 57 Å away (a
  crystallisation additive). The metals were never in the model input, so those three
  records are **not** identical-input replicates of the other two and cannot serve as
  calibration evidence. The genuine metal-free identical-input set is
  **{1ogt, 5ib1, 5ib2}**, and it still conflicts: 1ogt holds both conformers while
  5ib1/5ib2 hold only S2.

## What this does not show

- **One record per factorial cell** for mono and di, and single-record unmodified
  baselines (1ogt, 1of2). The displacement fields use ensemble means, so sampling noise
  is averaged, but there is **no across-seed uncertainty** on any cosine or magnitude
  here. That requires the replicate seeds pre-registered for the splice work and is not
  yet run.
- **Maximal training exposure.** All 13 records are in this project's `train_ids` and
  pre-cutoff. Nothing here speaks to unseen families, which remains the objective.
- **Mean-based vectors.** With broad ensembles the mean is a summary, not a structure;
  the 47% amplitude is partly ensemble spread, not only a systematic under-prediction.
- Physical validity is poor exactly where the interaction lives (2–13 of 50).
