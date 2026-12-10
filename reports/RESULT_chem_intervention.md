# Pretrained Boltz-1 responds to substitution, not to phosphorylation

Job 3661154. Scaffold **7CIQ**, peptide `RRFSRSPIRR`, position 4 varied across
seven chemistries, 5 diffusion samples per arm, MSA-free, pretrained Boltz-1.

This is the discriminating test for topic-3 question 3 -- *why* the model ignores
phosphorylation. It needs no crystal: the scaffold and every arm share one
peptide sequence, so nothing but the declared chemistry at P4 differs, and the
comparison is prediction-to-prediction.

## The paired estimand, and why the first analysis was wrong

`chem_intervention_analyze.py` compared the **first sample of each arm** against
a yardstick pooled over 70 within-arm pairs, and concluded "the chemistry IS
read." One draw against one draw is not comparable to a median over 70 pairs.
That is the same estimand defect recorded in `AUDIT_estimand_sweep.md`.

Redone paired: `--diffusion_samples 5` under one seed means sample *i* of every
arm starts from the **same initial noise**, so distance(arm_X sample *i*,
arm_Y sample *i*) holds the sampler fixed and isolates the chemistry. Five
paired observations per arm pair instead of one.

Pooled within-arm yardstick: **median 0.433 A**, IQR 0.276-0.634, n=70.

## Result

| arm at P4 | what it tests | paired median vs `none` | x yardstick |
|---|---|---|---|
| **sep4** | phosphoserine | **0.578 A** | 1.33x |
| **asp4** | charge mimic, no phosphate | **0.582 A** | 1.34x |
| **tpo4** | phosphothreonine | **0.558 A** | 1.29x |
| **ala4** | plain substitution -- *the null* | **0.557 A** | 1.29x |
| sep4_sep6 | two phosphates | 1.252 A | 2.89x |
| glu4 | glutamate | 2.989 A | 6.90x |

**The four single-substitution arms agree to within 0.03 A.** Adding a
phosphoserine moves the peptide exactly as much as swapping in an alanine.
Alanine is the null -- small, neutral, no phosphate, no charge. Phosphothreonine,
a different phosphate on a different backbone, gives the same number. Aspartate,
which mimics the charge without the phosphate, gives the same number.

**Reading.** The model registers that residue 4 changed identity and emits a
generic ~0.56 A perturbation. It does not distinguish a phosphate from an
alanine. That discriminates the mechanisms question 3 posed: this is
**inadequate chemical conditioning** -- the chemistry is not informative to the
model beyond "something changed" -- rather than a learned structural prior that
would respond and then be overridden. A prior strong enough to override real
conditioning would still have to *see* the phosphate first, and nothing here
shows it does.

## Two arms that are not evidence yet

**glu4 at 2.989 A is not credible as chemistry.** Aspartate and glutamate differ
by one methylene, and asp4 gives 0.582 A. A 5x difference between them is not
chemically sensible. glu4 also has the widest within-arm spread of any
single-substitution arm (max 1.554 A), consistent with that arm finding a
different peptide conformer rather than responding to glutamate. **Needs more
samples before it is interpreted at all.**

**sep4_sep6 at 1.252 A is confounded by arity.** It is two phosphates, but it is
also two substitutions. Without an `ala4_ala6` arm there is no way to tell
"more phosphate, more response" from "more substitutions, more response." The
control is cheap and has not been run.

## Scope

One scaffold, one peptide, five samples per arm, **pretrained Boltz-1 only**.
The fine-tuned arm produced nothing: `boltz predict` dies on our fine-tuned
checkpoints with `KeyError: 'complex_plddt'`, so every number here is the
pretrained model. Whether fine-tuning changes the picture is exactly the
interesting follow-up and it is currently blocked, not answered.

The ala4 null is what makes this result say anything, and it was in the design
from the start rather than added after the fact.
