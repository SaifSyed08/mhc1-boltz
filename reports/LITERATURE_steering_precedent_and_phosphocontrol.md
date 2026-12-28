# Adjacent steering methods, and a non-pMHC dataset for generalization

Closes thread 4 from the Phase-2 kickoff (confound audit / clash-guidance audit / literature
scoping), queued 2026-12-27 alongside the other two threads and not actually run until today.
Two questions: (1) does any published method anticipate this project's trunk-splice or
restraint approach to steering a structure-prediction diffusion model toward a known alternate
conformational state; (2) is there a usable non-pMHC dataset of matched phospho/non-phospho
structures, given this project's own pMHC held-out pairs are close to exhausted (only 2-3 clear
post-cutoff, above-noise-floor pairs exist). Research done by a dispatched agent with web/PubMed/
bioRxiv access; citations below are as it reported them, not independently re-verified against
the primary sources except where noted.

## 1. Adjacent-methods precedent

**Closest same-model precedent: ConforMix** (Richman, Karaguesian, Suomivuori, Dror;
arXiv:2512.03312, NeurIPS 2025). Runs on Boltz-1 (and BioEmu), no retraining. Mechanism is
twisted diffusion sampling (sequential Monte Carlo) with classifier guidance applied to the
denoised structure **in atomic-coordinate space**, not trunk/pair representation space -- a
different mechanism from this project's trunk-splice, and its RMSD variant biases toward a
target RMSD from the model's own default, needing no donor structure at all. Recovery fractions
(their Table 1): domain motion 0.69 vs 0.33 default; membrane transporters 0.33 vs 0.13; cryptic
pockets 0.45 vs 0.15; fold-switching 0.13 vs 0.13 -- zero improvement, a loose structural analog
to this project's double-phospho null, though via a wholly different mechanism, so the parallel
shouldn't be overstated. No phosphorylation case, no cosine-similarity metric, no significance
testing, and held-out generalization is an acknowledged caveat rather than a controlled test --
this project's p=0.05/p=0.50 held-out framework is more rigorous on that specific point.

**Closest "edit Boltz-1's own trunk" precedent: Jedryszek et al., "Probing and steering biology
across Boltz-1's trunk-diffusion boundary"** (arXiv:2608.11475, Aug 2026). Causally edits
Boltz-1's own trunk representation using SAE/probe-derived directions (helix, coil, strand),
not cross-record splicing. Helix/coil edits shift structure dose-dependently; the strand
direction, despite a high-accuracy probe, produced no measurable effect -- decodability did not
imply steerability, a cautionary data point for any trunk-level intervention. No phospho/PTM
content, no cross-record splicing, no held-out generalization test.

**Closest "generalizes across proteins" precedent: ConforNets** (Lee, Kalicki, Jeon, Qabel,
Fadini, AlQuraishi; arXiv:2604.18559, OpenFold3). Learned, channel-wise affine transforms on
pre-Pairformer pair latents, reusable across proteins via a "conformational transfer" task: a
model trained on one source protein induces a conserved change in family members. Conceptually
the nearest published analog to "generalizes to a held-out pair," but it is a **supervised,
trained** transform, not a zero-shot inference-time splice -- a materially different claim.

**MSA-level precedent (AF2 only, different layer entirely):** AF-Cluster (Wayment-Steele et
al., Nature 625:832, 2024) and SPEACH_AF (Stein & Mchaourab, PLOS Comput Biol 18(8):e1010483,
2022) redirect AF2 toward alternate states via MSA clustering / in-silico mutagenesis of MSA
columns -- input-level, not internal-representation-level, AF2-only, no phosphorylation.

**Passive-evaluation precedent, motivates but doesn't anticipate:** Ramasamy et al. (bioRxiv
10.1101/2025.04.14.648669) benchmarks AF2/AF3/phospho-aware-AF3 against experimental ensembles;
all three mostly reproduce the dominant co-evolutionary state and miss phospho-specific
conformations. Supports this project's motivating premise; doesn't test any active steering.
(Lower-confidence than the arXiv items above -- the agent could only reach metadata/abstract
level on this one.)

**Closest precedent for the restraint arm specifically:** CryoBoltz (Raghu, Levy, Wetzstein,
Zhong; arXiv:2506.04490, NeurIPS 2025, code at github.com/ml-struct-bio/cryoboltz) guides
Boltz-1's diffusion trajectory per-step with a coarse-to-fine OT + physics-based potential to
resolve multiple conformational states from cryo-EM data. "Inverse problems with experiment-
guided AlphaFold" (Maddipatla et al., arXiv:2502.09372) frames AF3 as a sequence-conditioned
prior for posterior inference against experimental data. Both are the nearest published kin to
the flat-bottom-restraint idea in `src/state_restraint.py`; neither was confirmed (abstract-
level access only) to use a flat-bottom-harmonic form specifically.

**Bottom line:** no paper found that splices one record's trunk representation into a
*different* target record's diffusion sampler to recover a known conditioned state, and nothing
anticipates the phosphorylation-conditioning angle for active steering -- the project's specific
operation is not pre-empted. But every citation above is a 2025-2026 preprint: this sits in a
suddenly crowded, fast-moving niche (inference-time steering of AF3-family diffusion toward
alternate states, without retraining) that did not exist a year ago. Worth moving on write-up
promptly and framing related work carefully, not claiming more novelty than the trunk-splice
operation itself actually has.

## 2. The phosphocontrol dataset, as a non-pMHC generalization source

**Confirmed real:** Correa Marrero, Mello, Sartori, Beltrao, "Global comparative structural
analysis of responses to protein phosphorylation," bioRxiv 10.1101/2024.10.18.617420 (2024-10-20),
published Nature Communications 16:9407 (2025), DOI 10.1038/s41467-025-64116-4. Dataset: Zenodo
10.5281/zenodo.14217158.

**Contents:** 225 proteins, 347 phosphosites (from a raw pool of 484/812, filtered on alignment
coverage >=0.25 and sequence similarity >=0.75), spanning 55 Pfam domains with >=10 structures
each -- kinases (CK1delta, Aurora A, p38 MAPK, CaMKII), EF-Tu, discoidin-2, acyl-CoA synthetase,
an aspartyl protease domain. **No MHC/HLA/TCR/peptide-receptor complexes** -- confirmed by
direct search of the paper text. Different animal from pMHC (intramolecular conformational
response, not a complex interface), which is exactly the diversity worth having if the pMHC
pool really is exhausted. Resolution filter <=3 Å, R-free <=0.3 (X-ray/EM).

**License:** the Zenodo dataset itself is CC-BY-4.0 (confirmed). The bioRxiv preprint PDF is
CC-BY-ND (no derivatives) -- don't reproduce its figures. The published Nat Commun article is
very likely CC-BY-4.0 (the journal's standard OA policy) but this wasn't independently confirmed
(nature.com did not load for the research agent).

**What it does NOT give for free:** per-pair PDB deposition dates (needed for Boltz-1's
2021-09-30 pretraining cutoff) and an explicit crystallographic noise floor (this project's own
~0.87 Å pMHC figure should NOT be assumed to transfer to an arbitrary other protein). To build a
candidate pair list: pull `filtered_df.xlsx` from the Zenodo record, get both PDB IDs per row,
query `https://data.rcsb.org/rest/v1/core/entry/{id}` for `rcsb_accession_info.deposit_date`,
keep pairs where both postdate the cutoff, then establish each candidate's own noise floor via
**CoDNaS / CoDNaS 2.0** (Monzon et al., PMID 23846747 / 27022160 -- ~12,700 proteins, redundant-
conformer max pairwise CA-RMSD already computed) rather than borrowing pMHC's number. Alternatives
checked (KinCore, ConforNets' own KLIFS DFG-in/out set of 11 pairs, a 12-kinase "catalytically
primed" set) are all kinase-only and smaller; phosphocontrol's non-kinase diversity plus
already-done pair-matching plus open license makes it the better fit of what's publicly available.

## 3. A cheaper lead, found while checking: unused phospho-pMHC PDB entries

The same research pass flagged 8 known phospho-pMHC PDB entries (3BH8, 3BH9, 2BHB, 3BGM, 3FQT,
3FQU, 3FQW, 7CIR) and suggested checking whether any sit unused in this project's existing pool.
7CIR, 3FQT, 3FQU are already in use. Checked the other 5 directly against
`score_state_contrast.py`'s `RELEASED` table and RCSB's own entry metadata:

| PDB ID | In `RELEASED` table? | What it actually is | Deposit date |
|---|---|---|---|
| 3FQW | Yes, 2009-03-03 | "Phosphorylation of self-peptides alters HLA Class I-restricted antigen presentation and generates tumor specific epitopes" -- HLA-A2 class I MHC, phosphorylated self-peptide (allele/peptide name not resolved from the entry-level API; needs the polymer-entity endpoint) | 2009-01-07 |
| 3BH8 | No | "RQA_M Phosphopeptide Bound to Human Class I MHC HLA-A2" | 2007-11-28 |
| 3BH9 | No | "RTY Phosphopeptide Bound to Human Class I MHC HLA-A2" | 2007-11-28 |
| 3BGM | No | "PKD2 Phosphopeptide Bound to Human Class I MHC HLA-A2" | 2007-11-27 |
| 2BHB | No | **Not MHC at all** -- Zn-substituted E. coli Aminopeptidase P. False lead; drop it. |

3BH8, 3BH9, 3BGM, and 3FQW are all genuine HLA-A2 phosphopeptide structures from 2007-2009, well
before the 2021-09-30 cutoff -- the same vintage as 3FQT/3FQU, almost certainly from the same
structural-genomics push, and NOT currently in `score_state_contrast.py`'s table (3FQW is in the
table but 3BH8/3BH9/3BGM are not, meaning the table was never built to include them -- an
omission, not a finding that they're unsuitable). 2BHB is a false lead from title-matching and
should be dropped.

**Peptide sequences resolved (2026-12-27, continued).** Pulled the polymer-entity records for
3BH8/3BH9/3BGM directly:

| PDB | Source protein | Peptide (as deposited) | Canonical | Phosphosite |
|---|---|---|---|---|
| 3BH8 | Lymphocyte-specific protein 1 (LSP1, UniProt P33241, res 249-258) | RQA(SEP)IELPSM | RQASIELPSM | position 4 |
| 3BH9 | Protein POF1B (UniProt Q8WVV4, res 53-62) | RTY(SEP)GPMNKV | RTYSGPMNKV | position 4 |
| 3BGM | Ser/Thr-protein kinase D2 (PRKD2, UniProt Q9BZL6, res 526-534) | RQA(SEP)LSISV | RQASLSISV | position 4 |

All three heavy chains are the same HLA-A2 sequence (identical to 3BH8's) and all three
phosphosites sit at **position 4** -- the same position this project's own P4-P5/P4-P7 restraint
targets, and the same position as 7CIR/7CIQ's own phosphosite. Not a coincidence worth reading
into mechanistically (HLA-A2 nonamer/decamer anchoring conventions favor P2 and P9/P10 for pocket
anchors, leaving P4 as a common central/TCR-facing position across many HLA-A2 phosphopeptide
depositions from this era), but it does mean these three are structurally the right shape to
reuse this project's existing P4-P5/P4-P7 restraint and scoring machinery with no redesign.

**2026-12-28, resolved -- and the resolution lands on ground this project has already walked,
with an existing caveat that must travel with it.** Dispatched the deferred sequence search.
Direct RCSB sequence queries, not inference from paper text:

| phospho entry | peptide | apo counterpart | verdict |
|---|---|---|---|
| 3BGM (PRKD2) | RQASLSISV | **4NNY** (exact match; 4NNX is its phospho duplicate) | exact apo pair exists |
| 3BH8 (LSP1) | RQASIELPSM | **4NO0** / 4NO2 (same peptide, extended 12-mer register RQASIELPSMAV, not the exact 10-mer) | close, not exact |
| 3BH9 (POF1B) | RTYSGPMNKV | none found anywhere in the PDB (exact and shifted-window search both exhausted) | no apo counterpart exists |

4NNY/4NNX and 4NO0/4NO2 are not new discoveries -- **they are this project's own existing
benchmark pairs** (`score_phosbench.py`'s `PAIRS`), from a 2013-2014 re-crystallization of the
same PRKD2 and LSP1 phosphopeptide lineages by the same research group (Mohammed et al., DOI
10.18632/oncotarget.16952) that produced 3BGM/3BH8 in 2007-2009. The sequence search closed the
loop between a literature lead found this session and infrastructure this project has carried
since 2026-12-14, not a new pair to add.

**The caveat that must travel with this, every time:** `RESULT_why_4nnx_works_unexplained.md`
already put this project's own thorough, multi-angle investigation of 4NNY/4NNX on record --
phosphosite burial, sterics, H-bonds, electrostatics, and displacement-field shape all measured,
none separating 4NNX's apparent success from pairs that fail -- and concluded **"I cannot
explain why 4NNY/4NNX works, and the most parsimonious reading is that it does not mean
anything... no theory should be built on this pair."** So confirming that 3BGM's peptide has a
genuine apo counterpart does not hand this project new positive evidence; it hands back the same
single, unexplained, possibly-coincidental data point under its older PDB codes. 4NO0/4NO2
carries its own standing caveat too (`RESULT_4no_sensitivity_analysis.md`): a real receptor
chain (LILRB1, a crystallisation chaperone per the primary paper, not a biological confound, but
still an input-composition mismatch) means it is reported on its own line, never pooled with
matched pairs. POF1B/3BH9 remains the one case with no apo counterpart at all -- not a held-out
pair candidate, full stop, unless a future deposition creates one.

**Bottom line for this lead:** it does not open a new, clean held-out generalization pair. The
two peptides that do have apo counterparts are the project's own already-exhausted 4NNY/4NNX and
already-caveated 4NO0/4NO2; the one peptide without prior history (POF1B) has no counterpart to
pair it with. This closes the thread rather than advancing it -- recorded so a future pass does
not rediscover 4NNY and mistake it for new evidence.
