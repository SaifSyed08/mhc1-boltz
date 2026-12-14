# Fine-tuning track: explicit phosphorylation conditioning + differential supervision

**Status 2026-12-13: design, with the two data sources inspected. No training run
yet. Pursued independently of contrast guidance, by design: the two answer
different questions (amplify what the model knows vs teach what it doesn't).
Nothing sent to Ernest or Dima.**

## 0. A correction to the record

I attributed the mask / extra-Evoformer-block / peptide-loss-mask architecture to
AF3-p and used AF3-p's small, non-significant gain (73% vs 70%, p = 0.32) as a
reason to discount fine-tuning. Both were wrong:

* **AF3-p (Ramasamy et al.) is plain AlphaFold3 given phosphorylated inputs.** It
  is not a fine-tuned model, so its result is not evidence about targeted
  fine-tuning in either direction.
* The architecture is **Phospho-Tune** (bioRxiv 2024.02.29.582580), a fine-tune of
  AlphaFold-multimer. I read its Methods directly rather than trusting the
  secondary summary.

## 1. What Phospho-Tune actually is (read from the preprint)

| | |
|---|---|
| base | AlphaFold-multimer (AF2 lineage, 48 Evoformer blocks) |
| conditioning | a **binary mask** of phosphorylated positions; **three new layers in the input embedding**: one linear layer into the single (amino-acid) representation, two into the **pair** representation |
| other changes | +1 Evoformer block was best; a re-trained PredictedLDDT head (MAE 15.06 -> 7.8) |
| loss | peptide-weighted loss and a 5 A peptide mask were tried; **"did not result in substantial improvements"** |
| data | **967** PDB structures with SEP/TPO/PTR, resolution <= 3 A, phosphosite within 5 A of the protein, peptides cropped to +-4 residues, MMseqs2 MSAs, HHsearch-clustered; train = 512 chronological (1993-2017), val/test by cluster |
| result | peptide lDDT 52.74 -> 76.51 (top-1); a **shifted-mask control** (mask moved two residues) made the model modify the wrong serine |
| task | **single-state accuracy.** No paired P/NP contrast and no state-dependence claim. |

Two consequences for us:

1. **The shifted-mask control is the one to copy**: it shows the model uses the
   mask for something specific rather than for being "a different input".
2. **Its gain is for a model that otherwise has no phosphate in the input.** AF2
   sees sequence only. Boltz-1 already receives the phosphate's atoms, names and
   reference geometry through the atom encoder, so the *information* the mask adds
   is mostly redundant here; what it could add is a **token-level handle that
   makes the model route that information**. Whether that matters is empirical and
   is exactly what the comparison below tests. I would not predict a Phospho-Tune-
   sized gain.

## 2. Data

### 2a. Zenodo 10.5281/zenodo.15365572 (inspected)
`Pathmanaban/AlphaFold-phospho-conformation` v1.0.1, CC-BY-4.0, 12.6 MB: notebooks
plus the data tables behind a phospho-conformation study.

`Supplementary _Table_S1.txt` is a **paired-supervision table**: each row is a
phosphorylated chain and a non-phosphorylated chain of the same UniProt protein at
the same site.

| | |
|---|---|
| pairs | **2,677** |
| distinct UniProt proteins | **109** (so ~25 pairs per protein: effective independence is ~109, and every split must be BY PROTEIN) |
| distinct PDB ids | 1,848 |
| modified residue | Y 999, T 941, S 737 -> **PTR, TPO and SEP all present** (our MHC set is SEP-only) |
| sites per pair | 1: 1,616; 2: 988; 3+: 73 |
| resolution (phospho side) | median 2.10 A; 2,110 / 2,677 <= 2.5 A |
| vs Boltz-1 cutoff | **both-train 1,688; MIXED 851; both-post 137**; 1 unknown |

Caveats, stated now: (i) "paired" means same protein and site, **not** that the
conformation changed. Whether a pair is *responsive* or a *control* has to be
computed from coordinates, exactly as with the MHC set. (ii) A pair can differ in
ligands, constructs or crystal form, which are confounds the MHC pairs largely avoid.
(iii) These are whole proteins, not peptide-in-groove complexes; the transfer to
peptide-MHC is an assumption, not a result. (iv) 851 MIXED pairs have one member in
Boltz-1's pretraining set and one not; they are neither a clean recall nor a clean
generalisation test and are kept out of evaluation.

### 2b. A Phospho-Tune-style single-state set (to reconstruct)
Criteria are in the paper (section 1). The dataset itself is not distributed. My
attempt to enumerate SEP/TPO/PTR entries through guessed RCSB search attributes
returned HTTP 400 for all of them, so **the enumeration attribute is still to be
found** (the mmCIF `pdbx_struct_mod_residue` category is the likely route).

### 2c. Our own MHC pairs
Ten pairs, with the train/post labels already attached. The **post-cutoff** pairs
(7ciq/7cir, 7ciq/7dyn, 7rzd/7rzj, 7s8f/7s8a, 7s7e/7s7f) are the final held-out test
and must never enter training.

## 3. Method: explicit conditioning without touching tokenisation

A token-level binary feature `phospho_mask`, derived from the residue name
(SEP/TPO/PTR, and OSE/E7P for the MHC set). Every atom token of a modified residue
carries the flag, so **no token is added, removed or retyped** — the failure that
sank parent typing (`RESULT_parent_typing_fails_and_sham_explains_why.md`).

Three zero-initialised layers, mirroring Phospho-Tune:

```
s_inputs  += W_s  · m_i                      # single representation
z_init    += W_zi · m_i  +  W_zj · m_j       # pair representation (row / column)
```

**Zero initialisation matters**: the model must start bit-identical to Boltz-1, so
any change at step 0 is a bug and the first training step is a free inertness test.
Candidate extra pair term `m_i * m_j` is an ablation, not default.

## 4. Differential supervision

Plain structure loss teaches each crystal separately. A pair carries more: the
*difference*. For a pair (P, NP) sharing atoms S, run both at the SAME noisy
coordinates and noise level (the discipline from the guidance work, so the
difference is the conditioning effect and not two diverging chains):

```
L_diff = || (D_P(x_t)[S] - D_NP(x_t)[S])  -  (x*_P[S] - x*_NP[S]) ||^2
```

with the two crystals rigidly aligned on the shared receptor atoms first, and the
loss applied in the groove frame the scorers use. It is exactly zero-information for
a control pair whose crystals agree, which makes control pairs a built-in
regulariser: **the model is rewarded for NOT moving where the crystals don't.**

## 5. The comparison you asked for

A 2 x 2 plus controls, all from the same Boltz-1 checkpoint, same data, same step
count, same learning-rate schedule:

| arm | mask | differential |
|---|---|---|
| zero-shot | - | - |
| **A. ordinary FT** | no | no |
| **B. explicit conditioning** | yes | no |
| **C. differential only** | no | yes |
| **D. both** | yes | yes |
| shifted-mask control | yes (mask moved 2 residues) | as D |
| sham-pair control | yes | pairs scrambled across proteins |

The factorial structure is the point: it separates the effect of the mask, the effect
of the paired loss, and their interaction, which a single "we fine-tuned it" arm
cannot. The shifted-mask and sham-pair arms are the specificity controls; without
them a gain is uninterpretable, as the sham showed for typing.

**Evaluation, fixed in advance:** split by protein cluster; test on post-cutoff
records only; the MHC post-cutoff pairs as the final held-out check; every number
through the chemical-validity gate and reported with and without it; controls must
stay quiet; the train/post label on every row; **single seed is not enough, so >= 2
seeds per arm** or the comparison is not interpretable.

## 6. Risks, in the order I'd worry about them
1. **Leakage.** 1,688 pairs are in Boltz-1's pretraining; the test set must be
   post-cutoff and protein-disjoint from training, or this measures recall again.
2. **109 proteins.** A fine-tune can memorise 109 families. Leave-protein-out splits
   and a small adapter (low-rank on the phospho pathway, not the whole network)
   are the guard.
3. **MSAs.** Our runs use them. ~109 UniProt MSAs shared across each protein's P and NP
   members is cheap *if* an MMseqs2 route is reachable from LS6; not yet checked.
4. **Geometry.** Fine-tuning can shift the 30% vs 5% bond-violation defect either
   way. The validity gate is a training-time monitor, not just an evaluation.
5. **My prior.** I expect arm D to beat A, but I don't expect a Phospho-Tune-sized
   jump: the phosphate is already in Boltz's input. If B ~ A, that is informative
   about where the information bottleneck is.

## 7. First steps (no GPU)
1. Filter S1 to pairs with matched constructs, <= ~350 tokens, resolution <= 2.5 A.
2. Download and process their structures; **label each pair responsive or control by
   computing its own displacement against the NP-vs-NP baseline**, instead of
   assuming "paired = changed".
3. Find the RCSB enumeration route for the Phospho-Tune-style set.
4. Check whether an MMseqs2/ColabFold route exists from LS6 for ~109 MSAs.
5. Implement `phospho_mask` + the three zero-init layers with the step-0 bit-identity
   test and a mutant (mask ignored, mask applied to the wrong residues) before any
   training job.

## 8. Addendum 2026-12-13: what the S1 table looks like once filtered

Filter: one phosphosite on each side, both members <= 2.5 A, the two members are
different PDB entries. 2,677 -> **882 pairs, 50 proteins**.

| | |
|---|---|
| both pre-cutoff (train) | 584 |
| mixed | 251 |
| **both post-cutoff** | **47, from only 5 proteins** |
| residues | Y 337, T 293, S 240 |
| concentration | top proteins hold 170 (P24941), 164 (P01112), 102 (P11309), 59 (P06276) pairs |

Consequences, which change the plan:
1. **Effective n is about 50, not 882.** Four proteins supply ~500 of the pairs.
   Without per-protein weighting the fine-tune learns CDK2 and KRAS. Sample
   one-best-pair-per-protein (38 train, 26 mixed, 5 post) or weight by 1/count.
2. **The external post-cutoff test is five proteins.** That can detect a large effect
   and nothing subtle. The MHC post-cutoff pairs (5 families) are the other held-out
   set; together they are still small. Leave-one-protein-out cross-validation on the
   train class is the only way to get a usable error bar, at real compute cost.
3. These are kinases and a GTPase: a **different physical regime** from a nonamer in a
   groove. Transfer to MHC is an assumption this design cannot validate except on the
   MHC post-cutoff pairs themselves.
