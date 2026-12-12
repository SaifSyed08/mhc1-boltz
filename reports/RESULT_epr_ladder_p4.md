# The EPR ladder: direction right, magnitude short, and the error floor measured

2026-12-11. Job 3670484 (`epr7_dump`), 10 diffusion samples/record, pretrained
Boltz-1 v1.0.0, no restraints. Burial scored by `pred_sasa.py` at **position 4**.

## Why this series and not the one I invented

Earlier today I built a P6 ladder (ala6/asn6/asp6/glu6/sep6) by mutating 7DYN in
silico. It has no ground truth: nothing says what any of those structures should
look like. This series is strictly better and already existed in the validation
split.

All seven records share **one identical 9-mer scaffold, `E-P-R-x-P-S-H-S-M`**,
with the chemistry varying only at position 4:

| record | P4 | chemistry |
|---|---|---|
| 7RZD, 7S8F | SER | unmodified, **two** crystals |
| 7RZJ, 7S8A, 7S8E | SEP | phosphoserine, **three** crystals |
| 7S79 | E7P | phosphonate analogue |
| 7S7D | OSE | sulfo-analogue |

Four chemistries at one site, same sequence, with within-chemistry replicates.

**I nearly threw this away.** My chain picker selected the smallest chain by atom
count, which is solvent (GOL/CL/NA/ACT), so the first pass reported "SER at
position 6, no modifications anywhere" and I wrote that the published assignment
looked fabricated. It was not: the modification is at position 4, and position 6
is SER in every member of the scaffold, so scoring the default position 6 finds
an unmodified serine seven times and looks like a flat negative. **A ladder that
comes back perfectly flat is a reason to check the index before believing it.**

## Result

Burial: 1.0 = fully occluded, 0.0 = as exposed as the peptide alone.

| record | chem | crystal | predicted (mean of 10) | error |
|---|---|---:|---:|---:|
| 7RZD | SER | 0.385 | 0.153 | -0.232 |
| 7S8F | SER | 0.283 | 0.153 | -0.130 |
| 7RZJ | SEP | 0.741 | 0.367 | -0.374 |
| 7S8A | SEP | 0.800 | 0.412 | -0.388 |
| 7S8E | SEP | 0.781 | 0.410 | -0.371 |
| 7S7D | OSE | 0.624 | 0.318 | -0.306 |
| 7S79 | E7P | -- | NOT SCORED | -- |

### 1. The chemistry effect is real in the crystals
SER mean 0.334 -> SEP mean 0.774: phosphorylation **buries** P4 by **+0.44**.

### 2. The model gets the sign right and the size wrong
Predicted SER 0.153 -> SEP 0.396: **+0.24**, about **55%** of the crystal effect.
It is not blind to the phosphate -- a useful correction to any claim that Boltz-1
ignores PTM chemistry outright -- but it under-reads it by roughly half, and it
is too exposed in **all six** scorable records. The bias is one-directional, not
scatter.

### 3. The error floor, measured rather than assumed
The two SER crystals differ from each other by **0.102** and the three SEP
crystals span **0.059**. That spread is irreducible for any sequence-only
predictor, because the model cannot know which crystal it is being compared
against -- and it demonstrably cannot: **the two SER records receive identical
predictions to three decimals, per sample** (0.108 / 0.175 / 0.223 for both).
Same input, same output; the model is deterministic in sequence.

So the comparison that matters is error vs floor: errors are **0.13-0.39**
against a floor of **~0.10**. The shortfall is **real signal, not
crystallographic noise** -- which is exactly the objection this series is able
to answer and the invented P6 ladder never could.

## What is NOT claimed

- **E7P (7S79) was not scored.** The phosphonate replaces the ester oxygen OG
  with carbon, so the shared SER/SEP atom set `{N,CA,C,O,CB,OG}` does not exist
  in it. It needs its own atom set; it is not quietly dropped, and the
  phosphonate-vs-phosphate contrast -- the most interesting rung, since it
  separates charge from geometry -- is still open.
- **Burial is one projection.** It is not RMSD and not a pose. A model could in
  principle get burial right with the phosphate pointing the wrong way.
- **n=10 at one seed per record**, no MSA-regime comparison, and 7RZJ predicts
  0.367 against 7S8A/7S8E's 0.410, so the three SEP records are not identical
  systems despite the identical peptide; the receptor chains differ.
- Nothing here is independently audited yet. The audit agent died at a usage
  limit mid-run earlier today with no findings delivered.
