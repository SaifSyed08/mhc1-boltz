# MHC-Fine vs our Boltz-1 pipeline: a quick comparison

2026-12-22. Answers the bioinformatics-paper link: compare their approach to ours, not
just assess relevance. Paper: Kalitin, Beigi, Glukhov, ..., Padhorny, Kozakov,
"On the compressibility of domain-specific AlphaFold models: a case study in MHC-peptide
structure prediction", Bioinformatics 42(12) btag703. Full text paywalled; numbers below
are from the readable abstract + methods/results, not independently reproduced.

## What they built

MHC-Fine: AlphaFold2-Multimer fine-tuned specifically for MHC-peptide complexes, with
three domain-specific changes AF2/AF3/Boltz don't have: (1) 50 Evoformer blocks instead
of 48, (2) a template-selection step that picks the "most optimal" template rather than
AF2's default pick, (3) a peptide-weighted loss term computed on masked peptide regions
only. Then "MHC-Fine Light": the same model with its MSA dependency removed (3-phase
fine-tune: noising, activation decay, skip connections) and Evoformer blocks pruned via
Taylor-saliency distillation. Both need an MSA-generating pipeline at training time;
Light drops it only at inference.

Trained on 944 MHC-peptide PDB structures (60/40 split by release date); tested on 78
complexes released on/after 2023-02-22 (21 alleles, mostly 9-mers, 76% human/19% mouse).

## Head-to-head on their own non-phospho test set

| model | peptide Cα median RMSD | % under 2 Å | needs MSA |
|---|---|---|---|
| AlphaFold2-Multimer | 1.008 Å | 78.2% | yes |
| Boltz | 1.026 Å | 83.3% | yes |
| AlphaFold3 | 0.802 Å | 82.1% | yes |
| **MHC-Fine** | **0.829 Å** | **85.9%** | yes |
| MHC-Fine Light | 0.698 Å | 87.2% | **no** |

MHC-Fine (and especially Light) beats stock Boltz on their benchmark. Specialization
comes entirely from fine-tuning + architecture tweaks + training-data curation on
MHC-peptide complexes specifically -- not from anything PTM-related.

## Where it doesn't overlap with our problem at all

Nothing in the readable text mentions phosphorylation, PTMs, or any treatment of
alternate/state-dependent peptide conformations. Their 78-complex test set is unmodified
peptides; the whole paper is an accuracy/speed trade-off story for the single-conformation
case. It answers "how do you predict ONE correct pMHC structure faster/better", not our
question, "how do you predict the RIGHT ONE of several real, discrete, PTM-dependent
conformations."

## What this means for us

1. **MHC-Fine's gains are orthogonal to ours, and probably stackable.** Their
   improvements (extra Evoformer blocks, peptide-weighted loss, template selection,
   MSA-free distillation) are all about general peptide-pose accuracy, which doesn't
   compete with anything we've done on the phospho-conformation-selection side -- it's a
   better base model, not a different answer to our question.
2. **It's a stronger non-phospho baseline than Boltz** (0.829 vs 1.026 Å on their set).
   If a phospho-conditioning fix were ever to be attempted on a different base model,
   MHC-Fine's architecture (peptide-specific loss, template selection) is a more natural
   target than Boltz/AF3's general-purpose one -- but there is no public phospho-capable
   version of it, and it would need the same kind of state-dependent-conformation work
   from scratch.
3. **No evidence either way on whether MHC-Fine would show the same conformer-collapse
   failure mode we found in Boltz.** It wasn't tested on phospho peptides at all, so we
   can't say if its peptide-specific training would help or make no difference -- this is
   exactly the kind of question the (deferred) ColabFold-cuda cross-model test could
   eventually speak to, since that tool's AF3-lineage runner is the closer match in
   spirit, not MHC-Fine specifically (MHC-Fine's weights/code are on Bitbucket/Zenodo,
   not something ColabFold-cuda runs).

## Bottom line

Not a competing solution to our problem -- a better general-purpose pMHC structure
predictor with no PTM awareness. Worth knowing about (it's a stronger baseline, and
Ernest's own group's work), not worth adapting for the phospho-conformation question
specifically.
