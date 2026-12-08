# What is already published, and what is left for us

Checked 2026-12-08 against the **published** versions, not secondhand summaries.
Two papers were cited to this project as pre-empting its headline. Both are real
and both are relevant. Neither pre-empts as much as the summaries suggested, and
the reasons are specific enough to be worth writing down before a presentation.

Ernest or Dima may know these papers. Read them, do not cite them from this file.

---

## 1. Ramasamy, Zuallaert, Martens, Vranken (2026)

**"Assessing the relation between protein phosphorylation, AlphaFold3 models,
and conformational variability."** *Protein Science* 2026;35(1):e70376. Epub
2025-12-23. Preprint: bioRxiv 2025.04.14.648669.
Open access: https://pmc.ncbi.nlm.nih.gov/articles/PMC12723721/

### What they did

- 109 proteins, 253 phosphosites, 159 phospho structures, 1,695 non-phospho
  structures. Filtered from 185 proteins / 2,015 phosphosites by requiring
  substantial fragments, no missing residues, and at least 50 modelled residues.
- Human, mouse and rat canonical proteins. **Mostly the kinase superfamily**,
  then small GTPases and heat shock proteins.
- Three arms: **AF2** (taken from the AlphaFold2 Database), **AF3**, and
  **AF3-p**.
- Metrics: global full-chain CA RMSD and segment RMSD over +/-15 residues
  around the phosphosite (Biopython `Superimposer`); average-linkage
  hierarchical clustering with the threshold at 70% of maximum linkage distance.

### What they found

| model | aligns with the phosphorylated conformer | cluster alignment |
|---|---|---|
| AF3-p | 73% (80/109) | 81% |
| AF3 | 70% | 80% |
| AF2 | 64% | 71% |

No significant difference across models (chi-squared 2.28, p = 0.32; cluster
Kruskal-Wallis H = 4.20, p = 0.12). Per-model binomial tests against chance all
fail (AF3-p p = 0.44, AF3 p = 0.70, AF2 p = 0.84). Dominant-cluster alignment is
~98% for every model. 23% of proteins showed notable conformational drift on
phosphorylation.

Their own framing: *"These findings highlight the need for model refinement to
improve sensitivity to phosphorylation-specific structural changes"* and
*"AF3-p's inability to substantially outperform AF2 and AF3 raises questions
about its phospho-specific design."*

### Four limits that matter for us

1. **The AF3 arm was never told about the phosphorylation.** Verbatim:
   *"AlphaFold3 predictions were generated from the corresponding canonical
   UniProtKB protein sequences without any modifications."* So "AF3 misses
   phospho-specific conformations" is, for that arm, a statement about a model
   given no phospho input.
2. **How AF3-p received the modification is not stated.** The paper never
   mentions CCD codes (SEP / TPO / PTR) or a modified-residue field; it says only
   that a single JSON file was used for batch prediction. We supply SEP / TPO /
   PTR / E7P / OSE as actual modified residues and can show where the phosphate
   atom lands. They cannot.
3. **No MHC, no peptide-MHC, no peptide ligands at all.** The dataset is
   single-chain globular proteins -- kinases, GTPases, HSPs. A domain
   rearrangement in a kinase and a 9-mer repacking in a class I groove are not
   the same prediction problem, and the second is the one with clinical users
   (neoepitope and immunogenicity prediction).
4. **Their structure pairs are mostly in the training set.** They say so:
   *"most of these structural pairs are likely in the AF2 and AF3 training
   set."* Our 99 validation records are all deposited **after** Boltz-1's
   2021-09-30 cutoff.

### Where they agree with us, and the caveat

Their phosphoserine conclusion points the same way ours does: *"PTR drives the
most substantial conformational changes, followed by TPO, while SEP is
associated with minimal structural shifts"* (s2.6), and *"Among single
modifications, SEP showed the most stable conformations, with narrow RMSD
distributions."* That is independent support for the EPR family result -- SEP at
P4 does not select the conformer.

**But the paper is internally inconsistent on SEP and this must not be
oversold.** The Discussion says *"phosphoserine (SEP) shows intermediate
variability and minimal impact"*, which conflicts with s2.6 calling SEP the most
stable. Separately, s2.1 says *"TPO being the most frequent modification,
followed by PTR and SEP"* while the Figure 3 caption says *"the most common
single phosphorylation site SEP, followed by TPO and PTR"* -- directly opposite.
Cite the direction ("minimal impact"), which both passages agree on. Do not cite
a rank ordering.

---

## 2. Richman, Karaguesian, Suomivuori, Dror (2025) -- ConforMix

**"Unlocking hidden biomolecular conformational landscapes in diffusion models
at inference time."** NeurIPS 2025 poster. arXiv 2512.03312. Code:
github.com/drorlab/conformix.
Open access: https://pmc.ncbi.nlm.nih.gov/articles/PMC12687860/

### What they did

An inference-time method -- classifier guidance, filtering and free energy
estimation -- that needs no prior knowledge of the major degrees of freedom and
is explicitly complementary to better pretraining. **They implement it in
Boltz-1**: *"We first implement ConforMix in Boltz-1."*

Test sets: 38 domain-motion proteins (Lewis et al. + OC23), 15 membrane
transporters (TP16), 31 cryptic-pocket proteins, 15 fold switchers, SemiSWEET,
and a hammerhead ribozyme.

### The two sentences that matter to us

> *"Boltz-1 typically predicts only one distinct conformation for a given
> input."*

> *"On these sets, Boltz alone typically recovers only a single conformation."*

And the baseline they beat:

> *"We also compare to default Boltz sampling with 1,000 samples."*

On SemiSWEET: *"Boltz by default predicts only the occluded state for this
system"*, while *"with ConforMix-RMSD sampling, however, Boltz recovers all
three states."*

### What this does to our plans

**It pre-empts "Boltz-1 returns one conformation per input" outright.** That is
their stated premise, demonstrated at 1,000 samples. We should cite it as
established and stop presenting it as a finding.

**It does not pre-empt the best-of-N experiment, but it raises the bar.** They
showed 1,000 default samples do not recover multiple states for domain motions,
transporters, cryptic pockets and fold switches. Our systems differ in kind: a
short flexible peptide ligand whose conformational variation is backbone
repacking inside a fixed groove, not a rearrangement of the protein that
contains it. Whether that distinction matters is an empirical question, and
jobs 3655494 / 3655495 answer it for pMHC at N=100. The honest framing is
"extends a published negative result to a system class where it was not
obvious", not "discovers that Boltz under-samples".

**No phosphorylation anywhere in the paper, and no MHC.** ConforMix has nothing
to say about chemical conditioning.

---

## 3. What is left that is ours

| claim | status |
|---|---|
| Boltz-1 emits one conformation per input | **theirs** (ConforMix, at N=1,000). Cite, do not claim. |
| AF-family models miss phospho-specific conformations in globular proteins | **theirs** (Ramasamy, n=109). Cite, do not claim. |
| SEP specifically has little conformational effect | **shared.** They see it across 109 proteins; we see it crystallographically in one MHC groove with four P4 chemistries and no TCR. Independent agreement, worth stating as such. |
| Phosphorylation supplied as actual modified residues, with per-atom phosphate placement measured | **ours.** Their AF3 arm got no modification; their AF3-p input route is undocumented. |
| pMHC class I specifically; a peptide ligand in a groove, not a domain motion | **ours.** Neither paper has an MHC. |
| Post-cutoff held-out evaluation | **ours.** They note their pairs are probably in training. |
| The irreducible deposited floor: how much of the benchmark error no single-structure predictor can remove | **ours, pending a prior-art check.** Neither paper does error decomposition against an achievable bound -- Ramasamy measures cluster agreement, ConforMix measures state recovery. This idea has history in CASP and ensemble prediction, so it needs a literature search of its own before it is called novel. |
| Fine-tuning moves the model measurably toward that floor at matched settings | **ours.** |
| A deterministic, seeded evaluation protocol for Boltz validation | **ours**, and a methods contribution rather than a finding. |

## 4. Open literature question

The deposited-floor result is the one thing above that has not been checked for
prior art. Benchmark error decomposition into irreducible and reducible parts is
not a new idea in structure prediction, and conformational-heterogeneity-aware
evaluation has been discussed in CASP and in the crystallographic
alternate-conformer literature for years. **Do not call the floor novel until
that search has been done.** What is plausibly new is the specific application:
pMHC class I, computed from redundant deposits in a groove frame, used as the
denominator for a fine-tuning gain.

---

## 3. Zhao et al. (2022) — the deposition paper for our own phospho family

**"Phosphosite-dependent presentation of dual phosphorylated peptides by MHC
class I molecules."** Zhao, Sun, Zhang, … Gao, Liu. *iScience* 25(4):104013
(2022). PMID 35310951, PMC8931367, doi:10.1016/j.isci.2022.104013. Open access
(CC BY-NC-ND); full text read from the EuropePMC XML, not from a summary.

**This paper deposited 7CIQ, 7CIR, 7DYN and 7CIS.** They are its structures.
HLA-B*27:05 with RR10 (`RRFSRSPIRR`), Monop-RR10 (P4-pSer), Dip-RR10 (P4+P6
pSer) and **Dip-RR9**, described by the authors as "one residue shorter than
Dip-RR10".

### The sentences that matter, verbatim

On P4 alone:

> "Compared with peptide RR10, the phosphorylated P4-Ser residue of peptide
> Monop-RR10 **does not significantly alter the conformation at the P4 position
> or its adjacent residues**."

> "However, the addition of a phosphate group to the P4-Ser residue in
> Monop-RR10 does not lead to a significant conformational change in proximal
> amino acid residues **but causes a dramatic rearrangement of amino acid
> residues in the middle portion of the peptide**."

On P6, and where the change actually lands:

> "In addition to the phosphorylated P4-Ser residue in the Monop-RR10 peptide,
> there is a second phosphorylation at the P6 position in the Dip-RR10 peptide,
> and the conformational effects of this modification are **mostly observed at
> the middle portion of the peptide (P5–P8 positions)**."

> "However, such an interaction between Arg62 and the P4 phosphosite
> dramatically occurs in the Dip-RR10 complex **owing to local conformational
> changes in the peptide triggered by the secondary phosphosite**."

> "The side chain of the P6-Ser residue of Monop-RR10 is more deeply embedded
> into the peptide-binding grooves, leading to an even more pronounced bulged
> conformation at the P4 and P5 positions."

On the P1–P4 region being invariant across all four:

> "Peptides in these four HLA-B*2705 complexes resolved in this study have
> **structurally identical directions of side-chain extension at the P1–P4
> residues**."

On Dip-RR9, i.e. 7CIS:

> "Dip-RR9, which is **one residue shorter** than Dip-RR10, has a slightly
> flattened conformation with conformational repositioning of the P4–P8
> residues in the peptide-binding grooves."

> "Both Dip-RR9 and Monop-RR10 complexes have almost identical relative amino
> acid positions around the P4 phosphate group."

### What this does for us — and it is the best news of the week

**Our P6 result is independently corroborated by the deposition paper of a
different peptide family.** We measured, in the seven-member EPR family on
HLA-B*07, that the A/B conformer difference sits at **P6 (2.17–2.49 Å)** while
P4 carries essentially none (A-vs-B 0.202 Å against within-cluster 0.133/0.173),
and that dropping the P4 CA changes no basin call
(`reports/RESULT_epr_family.md` §8). Zhao et al. report the same division of
labour crystallographically on RR10/HLA-B*27:05: P4 phosphorylation does not
alter the local conformation, P6 phosphorylation drives the P5–P8 rearrangement.

So **"phosphorylation at P4 does not select the peptide conformer" is not a
model failure and not our discovery — it is published crystallography, and we
reproduce it in an independent family and allele.** That converts the project's
most awkward caveat into a result with a citation behind it. Cite Zhao in the
caption rather than waiting to be corrected with it.

**It also independently confirms the 7CIS length confound.** The authors
themselves attribute Dip-RR9's different conformation to it being one residue
shorter, with repositioning across P4–P8. So 7CIS differs from its twins by
length *and* chemistry, exactly as `reports/RESULT_metric_blind_spot.md` §3
found from the entity sequences, and it cannot carry chemistry information.

### Two cautions

* **Their claim is about P4 *monophosphorylation***. They explicitly do find a
  P4-region effect in the *di*phosphorylated complex, mediated by Arg62 and
  triggered by the P6 site. Do not flatten this to "P4 phosphorylation never
  matters" — the accurate version is "P4 phosphorylation alone does not alter
  the local conformation; the conformational change is driven by P6, and the P4
  phosphate's environment changes only as a consequence."
* Different allele from ours (B*27:05 vs B*07) and a different peptide. The
  agreement is a replication across systems, which is stronger than a
  within-system confirmation, but it is not the same system.
