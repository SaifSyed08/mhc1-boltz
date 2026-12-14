# 4no0/4no2: retained as a sensitivity analysis, with a receptor-mismatch caveat
Reinstated 2026-12-14 after reading the primary paper, having been retired earlier the same day
for a confound the paper addresses. See the corrected header of
`ERRATUM_4no0_is_a_receptor_complex.md`.

## What the primary paper says
According to PubMed, Mohammed et al.,
[DOI 10.18632/oncotarget.16952](https://doi.org/10.18632/oncotarget.16952):

* LILRB1 was a **crystallisation chaperone**. The authors could not crystallise the
  HLA-A2--RQA_Vnp complex by conventional means and used the receptor to obtain diffracting
  crystals. It is not part of the biological question being asked.
* Its binding site involves the **alpha3 domain and beta2-microglobulin**, not the alpha1-alpha2
  platform that forms the peptide-binding groove.
* They cite prior evidence that peptide conformations are **unchanged** by LILRB1 binding,
  because it binds outside the platform.

So the 2.540 A displacement is not attributable to receptor binding, and retiring the pair on
that basis was wrong.

## The caveat that remains, and why the pair is reported separately
What the paper resolves is the CONFORMATIONAL confound. What it does not resolve is an
**input-composition mismatch**: 4NO0's deposit carries a 195-residue LILRB1 D1D2 chain and 4NO2's
does not. Every other pair in the benchmark is matched in chain composition (verified by a
chain-composition audit of all 11 pairs; 4no0 was the only exception). That mismatch affects what
the model is given, not what the crystal shows, and it is a reason to report the pair on its own
line rather than to drop it.

Concretely: the two members are featurised from different numbers of polymer chains, so the
shared-atom set, the MSA depth per chain and the token budget all differ between them in a way
they do not for any other pair. None of that is known to bias the result in a particular
direction. It is simply not the same comparison as the matched pairs, so it is not pooled with
them.

## Reconciling their 2.1 A with our 2.540 A
Both are correct; they answer different questions, and the difference is entirely the
superposition convention.

| peptide | superposition | our value | theirs |
|---|---|---|---|
| PKD2 (4nny/4nnx) | peptide-on-peptide | **1.403** | 1.41 |
| RQA_V (4no0/4no2) | peptide-on-peptide | **2.086** | 2.1 |
| PKD2 | groove frame (ours) | 1.698 | -- |
| RQA_V | groove frame (ours) | 2.540 | -- |

Superposing peptide on peptide reproduces their published numbers **to within 1%**, which
confirms the underlying coordinates and atom correspondence agree. Our groove-frame convention
is consistently **1.20-1.21x higher** across both peptides, because it does not allow the peptide
to be rigidly re-fitted onto its partner: it measures displacement within the frame the receptor
defines, which is the quantity a prediction has to get right. A peptide-on-peptide RMSD quotes
the shape change after discarding any rigid repositioning in the groove; for asking "did the
peptide move", the groove frame is the right denominator, and for asking "did its shape change",
theirs is. The 1.20-1.21x ratio being the same for both peptides is the evidence that this is a
convention offset and not a disagreement.

## Status
* Reported on its own line, never pooled with the matched pairs.
* Carries the receptor-mismatch caveat wherever it appears.
* Its `responsive` regime label stands: 2.540 A in the groove frame, 2.086 A peptide-on-peptide,
  both far above the controls' 0.084-0.290 A.
