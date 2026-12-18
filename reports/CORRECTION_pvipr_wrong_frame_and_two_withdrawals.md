# CORRECTION: the pVIPR reference frame was wrong; two conclusions withdrawn

Date: 2026-12-18. Author: saifsyed08.
Corrects `reports/RESULT_pvipr_the_second_state_is_input_gated.md` (commit `21da941`).
No new compute: same 650 samples, re-referenced against each deposit's own crystal.
New: `scripts/analysis/pvipr_reference_states.py`, `data/processed/pvipr_reference_states.json`.

## The error

`pvipr_coverage.py` scored every record as "nearer altloc A or altloc B **of 1ogt**" —
one unmodified B\*2705 crystal. According to PubMed, Beltrami et al. 2008
(J Biol Chem 283:27189, PMID 18650441,
[DOI](https://doi.org/10.1074/jbc.M802818200)) report that mono-citrullinated
pVIPR-U5 is presented by B\*2705 and B\*2709 in conformations differing "drastically
from each other **and from the conformations exhibited by the non-citrullinated
peptide in a given subtype**." A two-way split defined on one unmodified deposit
cannot score that. Every citrullinated number in the previous report was measured
against a reference those records are not supposed to match.

## The experimental ground truth (deposits only, no model)

Subtype assigned from residue 116 in each deposit — B\*2705 Asp116, B\*2709 His116 —
so the assignment is checkable, not taken from the paper. Peptide Cα RMSD, shared
groove frame.

| contrast | RMSD | max dev |
|---|---|---|
| unmod: 2705 vs 2709 | **0.11** | 0.16 |
| B\*2705 unmod → mono-CIR | **0.35** | 0.55 |
| B\*2709 unmod → mono-CIR | **1.59** | 3.21 @p5 |
| **mono-CIR: 2705 vs 2709** | **1.61** | **3.53 @p5** |
| B\*2705 unmod → di-CIR | 1.56 | 3.01 @p5 |
| B\*2709 unmod → di-CIR | 1.60 | 3.08 @p6 |
| di-CIR: 2705 vs 2709 | 0.27 | 0.37 |

The subtypes present the unmodified peptide identically (0.11 Å), **diverge at
mono-CIR (1.61 Å)**, and converge again at di-CIR (0.27 Å). The interaction is real
and is confined to the mono-CIR cell.

**5def is B\*27:04 and 5deg is B\*27:06** — they *are* B27 subtypes (an earlier
version of this file wrongly said they are not). They differ from B\*2705/09 at
several groove positions besides 116 (5def 77:SER/152:GLU/211:GLY; 5deg
116:**TYR**/114:ASP), so they are excluded from the **two-subtype** factorial, whose
whole point is that B\*2705 and B\*2709 differ at 116 *and nowhere else*. They are
retained as additional-allele context.

## The 2×3 factorial already exists — no new compute needed for it

All six cells are populated by the existing 650-sample run (job 3691074), with the
heavy chain, β2m and peptide held fixed apart from the factor being varied.

|  | B\*2705 (Asp116) | B\*2709 (His116) |
|---|---|---|
| unmod | 1ogt, 5ib1, 5ib2, 5ib3, 5ib4 (250 samples) | 1of2, 5ib5 (100) |
| mono-CIR | 3b6s (50) | 3b3i (50) |
| di-CIR | 3dtx (50) | 3hcv (50) |

## Re-scored against each deposit's own crystal

| pdb | subtype | mod | crystal contains | P(S2) | verdict |
|---|---|---|---|---|---|
| 1of2 | 2709 | unmod | S1 only | 0.00 | **correct** |
| 5ib5 | 2709 | unmod | S1 only | 0.00 | **correct** |
| 5def | other | unmod | S1 only | 0.00 | **correct** |
| **3b6s** | **2705** | **mono** | **S1 only** | **0.02** | **correct** |
| **3b3i** | **2709** | **mono** | **S2 only** | **0.64** | **correct** |
| 3dtx | 2705 | di | S2 only | 0.90 | **correct** |
| 3hcv | 2709 | di | S2 only | 0.80 | **correct** |
| 5ib1 | 2705 | unmod | **S2 only** | 0.00 | **WRONG** |
| 5ib2 | 2705 | unmod | **S2 only** | 0.00 | **WRONG** |
| 1ogt | 2705 | unmod | S1 + S2 | 0.00 | under-covered |
| 5ib3 | 2705 | unmod | S1 + S2 | 0.00 | under-covered |
| 5ib4 | 2705 | unmod | S1 + S2 | 0.00 | under-covered |
| 5deg | other | unmod | S1 + S2 | 0.00 | under-covered |

**7/13 correct, 2/13 outright wrong, 4/13 under-covered.**

**The model assigns the correct discrete state in the interaction cell.** 3b6s stays
in S1 as its crystal does and 3b3i flips to S2 as its crystal does — the exact cell
Beltrami 2008 singles out. My earlier claim that "3b6s breaks the chemistry story"
was wrong: 3b6s is not an anomaly, it is the right answer, and treating it as noise
was a failure to check the experimental reference before calling a result anomalous.

**The failure is now located precisely: unmodified B\*2705.** 5ib1 and 5ib2 contain
only S2 and the model puts 0/50 there — flatly wrong, not under-calibrated. 1ogt,
5ib3, 5ib4 contain both and the model gives one. All five share the same heavy
sequence and peptide: **byte-identical inputs whose crystals disagree among
themselves**, answered S1 in all 250 draws.

## Withdrawn

1. **The ~50% calibration target.** It came from 1ogt's refined 0.50/0.50 occupancy
   generalised to all nine unmodified records. Unsupported: only 4 of 13 deposits
   model two conformers, and the unmodified B\*2705 deposits are not one
   equilibrium — two are pure S2, three are mixed. There is no single target
   probability, and "0/450 against a ~50:50 truth" is wrong in its reference as
   well as its pooling, because 1of2, 5ib5 and 5def are S1-only and 0/50 there is
   correct.
2. **"Conditioning works."** The data show **sensitivity** — the output distribution
   changes with the input — not correctness. Withdrawn as a general claim. What
   survives is narrower and better evidenced: in the one cell with an experimental
   subtype contrast, the discrete state assignment is correct on both sides.
3. The pooled P(S2) = 0.1815 is dead: chemistry-confounded *and* frame-wrong.

## What is NOT yet established

This is a **binary nearest-state call**. It does **not** show the predictions match
their own crystals in detail. Still outstanding, and all of it needs the prediction
dumps on LS6: min RMSD to each record's own deposit, experimental-vs-predicted
displacement **vectors** with directional agreement (cosine) and magnitude recovery,
physically valid recovery rates per cell, and inspection of the **continuous**
distributions before any bimodality claim is restated. The bimodality claim in the
previous report is suspended pending that inspection.
