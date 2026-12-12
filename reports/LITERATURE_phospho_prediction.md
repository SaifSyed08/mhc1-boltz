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

---

# 4. Prior art located 2026-12-09

Each claim below was checked against the source, not taken from a summary.

## 4.1 MHC-Fine. Glukhov et al., *Biophys J* 123(17):2902-2909 (2024)

doi 10.1016/j.bpj.2024.05.011; preprint bioRxiv 2023.11.29.569310. AlphaFold
fine-tuned on high-resolution class I pMHC crystals. **Median peptide Ca RMSD
0.66 A** (0.65 in the preprint), benchmarked against PANDORA and
AlphaFold-Multimer, with no anchor-residue input required.

Our fine-tune's clustered median is 0.781 A. **On peptide accuracy for class I
pMHC, this work is not state of the art, and the margin is not small.** Peptide
RMSD is therefore not an axis on which this project can claim a contribution.

## 4.2 Phospho-Tune. Glukhov et al., bioRxiv 2024.02.29.582580

AlphaFold fine-tuned on a curated phosphopeptide-protein complex set from the
PDB. **Peptide weighted lDDT, Top-1: 52.74 -> 76.51.**

Fine-tuning a folding model on phosphopeptides is therefore established. Two
things this prior work does not cover: phospho x **pMHC** specifically, and
whether the measured improvement reflects the model *reading the chemistry* as
opposed to other causes. The second is the question this project is positioned
to answer, and it requires a conditioning estimand rather than an accuracy one.

## 4.3 AlphaFold 3. Abramson et al., *Nature* 630:493-500 (2024), Extended Data Fig. 6

**The direct counter to any unqualified claim that these models ignore
phosphorylation.** AF3 run with the phosphorylation modelled, against AF3 run
with the parent residue substituted; SEP, TPO, PTR, NEP, HIP. **N = 76 clusters,
paired two-sided Wilcoxon, p = 1.6e-4**, conclusion: *"AlphaFold 3 generally
achieves better backbone accuracy when modelling phosphorylation."* Worked
examples 10.261 -> 2.104 A and 9.706 -> 0.424 A. AF3 also reports lower pLDDT on
the phosphopeptide when the phosphorylation is omitted.

### Why this does not refute the present finding, stated precisely

The two measure different quantities:

- **AF3's estimand is an accuracy delta** - does declaring the PTM improve RMSD
  against the crystal. Their worked examples are 9.7 and 10.3 A errors being
  rescued: gross mispredictions avoided once the correct atoms are present.
- **Ours is a conditioning response** - does the predicted conformer *move* when
  the chemistry changes, scaled by the within-input sampling spread.

A model can score better with the PTM declared, because the atoms exist, the
peptide is not catastrophically misplaced and confidence rises, while still
emitting the same conformer for both members of a matched pair. Those are
compatible observations. Our P6 burial measurement is in any case invisible to a
backbone-RMSD estimand by construction (`RESULT_metric_blind_spot.md`).

**Consequence for how results here are worded.** "The model ignores
phosphorylation" is not supportable as stated and conflicts with a larger,
peer-reviewed, controlled experiment. The supportable statement is: *declaring
the modification improves accuracy and still does not move the conformer; these
are different questions, and only the second is about conditioning.*

## 4.4 Training-window contamination is thoroughly established

Runs N' Poses (bioRxiv 2025.02.03.636309, ~2,600 post-cutoff systems); Masters,
Mahmoud & Lill, *Nat Commun* 16 (2025); the Mac1 prospective study (eLife
110475). One secondary source further reports **Boltz-2 at DockQ ~0.91 on
TCR-pMHC inside its training set against ~0.70 outside** - the same effect, in
this domain, at far larger n.

**VERIFIED 2026-12-09, and the secondary citation was imprecise.** The
0.91/0.70 figures are *not* in the Boltz-2 paper; they come from an arXiv paper
on fine-tuning Boltz-2 for affinity prediction, which attributes the
unseen-complex number to a further reference. However, a 2026 *Frontiers in
Immunology* TCR-pMHC quality-tier benchmark independently reports **Boltz-2 mean
DockQ falling from 0.88 on pre-cutoff complexes to 0.43 on post-cutoff
complexes** - the same phenomenon in this domain, and a *larger* effect than
ours. A bioRxiv unified TCR-pMHC assessment agrees in direction.

**Conclusion: `RESULT_cutoff_transfer.md` is a replication on its headline
claim.** That a Boltz-family model degrades across its training cutoff on
pMHC-like complexes is published. It belongs in Methods, not as a result.

**What is not pre-empted** is the two-model contrast: those papers measure one
model degrading, while ours measures pretrained degrading 60% *against* an
MSA-free fine-tune that stays flat (0.702 -> 0.722) having seen nothing after
2021-07-07. That contrast is what invalidates the earlier "matches
pretrained-with-MSA" summary, and it is worth one slide of support. Note the
comparisons are not exact: those benchmarks use DockQ on TCR-pMHC, ours uses
peptide CA RMSD on pMHC.

## 4.5 Chemical insensitivity is a documented general property

Buel & Walters, *Nat Struct Mol Biol* 2022 - AlphaFold2 does not predict the
structural impact of missense mutations. Reported follow-up work extends this to
invariance under mutation of a large fraction of residues. One phosphate on one
serine failing to move the output is a special case of a documented property.
**Cite it; do not claim it as a finding.**

## 4.6 What remains unclaimed by prior art

1. **The memorisation inversion.** 7CIQ and 7CIR were both deposited
   2020-07-08, inside Boltz-1's 2021-09-30 cutoff. Both the phosphorylated and
   unphosphorylated crystal of the same peptide are in training, and the model
   returns the same conformer for both. The contamination literature says
   memorisation *inflates* scores; this says memorisation does not purchase
   chemical discrimination. n = 3.
2. **Accuracy gain paid for in conditional coverage.** The fine-tune is
   responsive-and-wrong where pretrained is unresponsive. No prior art found
   measuring conformational coverage as the price of an accuracy fine-tune in a
   co-folding model. n = 7, one groove, one decisive record frame-dependent.
3. **The metric cannot see the atoms under study.** Modified residues are
   atom-tokenised, emit no CA token, and the default peptide RMSD drops exactly
   the residues a PTM study concerns. No accuracy benchmark could have detected
   a PTM conditioning failure.
4. **The response-ratio estimand** - predicted displacement over deposited
   displacement, normalised by within-input sampling spread. Not found elsewhere.

The limitation common to all four is n. It is not rigor.

---

## The nearest competitor, posted 2026-12-01: Soultana et al.

**"Distorted Phosphate Groups in Boltz-2 Predictions: A Benchmark of Four
Co-Folding Models on Kinase-Rich Phosphoprotein Crystal Structures."**
Soultana M, Odesanya OI, Gaitho M, Richman G (Omic Inc.). bioRxiv
**10.64898/2026.11.30.770179**, v1, 2026-12-01, CC-BY.

Found 2026-12-11. bioRxiv returns 403 to automated fetches; metadata and
abstract confirmed independently through the bioRxiv details API and Europe PMC,
which agree.

**What they did.** Four co-folding models (Boltz-2, Chai-1, Protenix-v1,
OpenFold3) over **63 phosphoprotein chains / 93 phosphosites**, kinase-rich,
from X-ray structures released after 2023-06-01. Chains are predicted
**in isolation**, and the observable is the **internal geometry of the phosphate
group**.

**What they report.**
- Boltz-2 placed a distorted phosphate at **60 of 93** sites in the top-ranked
  sample; Chai-1 and Protenix-v1 2 each, OpenFold3 none.
- **Boltz-1 showed no distortions** at the 23 sites where Boltz-2 distorted 19
  under the same workflow and seed.
- Every model is >2.0 A off at 15-20% of sites, with no detectable difference
  between models.
- pLDDT did not reliably separate distorted from intact phosphates. Low
  confidence at the phosphorylated residue predicted misplacement in all four
  models -- **but the same association held for unmodified hydroxyl oxygens.**
- **Steering potentials increased distortion.**
- Most chains had close training-period homologues, so the authors caution the
  rates may not generalise.

### Why this does not scope us out

> **CORRECTED 2026-12-11, twice over. The original version of this section
> overstated our position on both axes, and the corrected margin is narrower.**
>
> **(1) They report misplacement, not only internal geometry.** Verified via the
> bioRxiv details API and Europe PMC (`resultType=core`): *"each model misplaced
> the phosphate by more than 2.0 [A] at 15% to 20% of sites"*, across all four
> models, *"(differences between models not detectable)"*. So **positional
> accuracy is published**, with a threshold and a rate. The claim "ours is where
> it sits, theirs is how it is drawn" was false.
>
> **(2) They did run interventions.** Seeded runs *and* steering-potential runs
> (52 groups distorted). "Observational benchmark" is wrong as written. The
> accurate statement: their only intervention is **sampling-time steering**;
> they vary no binding partner and no conditioning variable.
>
> **Consequence for our own numbers:** the Boltz-1 7DYN P-atom error of
> **2.3-3.2 A** sits squarely at their 2.0 A misplacement threshold. That record
> is an *instance of their published phenomenon*, not a new one, and must not be
> presented as novel.

The overlap with `RESULT_phosphate_placement.md` is real, and narrower than this
file first claimed:

| | Soultana et al. | this project |
|---|---|---|
| system | single chains, **no binding partner** | peptide **in the MHC groove** |
| observable | internal geometry **and** position (>2.0 A at 15-20% of 93 sites) | position **relative to the groove**: burial and eversion, and whether the peptide's conformation responds to the chemistry |
| design | benchmark + **sampling-time steering** | **conditioning** interventions -- chemistry ladder, parent typing, contact restraints, basin re-entry |
| varies the binding partner | no -- there is none | yes |
| asks why | partly | yes: conditioning vs sampling vs confidence ranking |
| Boltz-1 positional accuracy | **not reported** (Boltz-1 appears only for distortion, 0/23 sites) | measured |

**What is genuinely left to us, after the correction:**

1. **The bound/groove context.** They fold chains in isolation, so burial and
   eversion are not observables they can compute at all. Whether a phosphate's
   *groove* position responds to its chemistry cannot be asked in their design.
2. **Boltz-1 specifically.** Their misplacement figures are Boltz-2, Chai-1,
   Protenix-v1 and OpenFold3; Boltz-1 appears only for distortion (none of 23
   sites). **Boltz-1's positional accuracy is unreported.** That gap is ours.
3. **Conditioning rather than sampling.** Chemistry ladder, parent typing,
   restraints, basin re-entry, and the conditioning / sampling / ranking split.
   Steering potentials are sampling-time; none of ours are.
4. **pMHC as a system**, absent from their set -- and the EPR ladder
   (`RESULT_epr_ladder_p4.md`) is a *matched* design they have no analogue of:
   one byte-identical receptor, one 9-mer scaffold, four chemistries at a single
   site, with within-chemistry crystal replicates.

**Keep their caveat attached, because it also protects us:** 54 of their 63
chains had a close training-period homologue, so their rates may not generalise.

### Three things to take from it

1. **A sharper framing for us, handed over by a citable source.** Boltz-1's
   phosphate *geometry* is clean in their benchmark. Our Boltz-1 result is that
   it fails to move P6. Those are compatible and together they say something
   better than either alone: **the chemistry is rendered correctly and then
   ignored contextually.** Worth a slide line, and it needs no hedging because
   the geometry half is theirs, not ours.
2. **A published warning against the obvious restraint design.** Steering
   potentials *increased* phosphate distortion. So a restrained run that drags
   P6 into the crystal pose must be checked for phosphate **internal** geometry,
   not only for P6 position -- otherwise "we got the structure" could mean "we
   got the position with a mangled phosphate". **Action: add a phosphate
   geometry check (P-O bond lengths, O-P-O angles, and the CB-OG-P-O torsion) to
   the p6pin scoring, and report it alongside burial.**
3. **Partial external support for the confidence leg.** Their pLDDT association
   with misplacement was **not phospho-specific** -- unmodified hydroxyls behaved
   the same. That is evidence the confidence head is not encoding anything about
   phosphorylation in particular, which is one third of the
   conditioning/sampling/ranking dissection, obtained without us having to prove
   it.

Their own stated limitation -- close training homologues -- is one we have
already addressed on our records in `RESULT_pretraining_cutoff.md`.

### Action item 2, done the same day, with a result

`scripts/geometry_audit.py` now measures the phosphate group itself on
SEP/TPO/PTR: the ester P-O, the three terminal P-O, and every O-P-O angle.
Accepted ranges are stated in the script (ester 1.45-1.78 A, terminal
1.38-1.68 A, angles 98-122 deg) and are deliberately generous: the job is to
catch distortion, not to grade refinement.

**Validated in both directions before being trusted.**

- *Negative.* Boltz-1 `pre/sep4_sep6`, 5 samples, 2 SEP residues each (10 in
  all): every bond **1.465-1.593 A**, every O-P-O angle **104.9-113.3 deg**.
  Zero violations, and the values sit near ideal tetrahedral with margin inside
  the thresholds, so the check is not primed to fire spuriously.
- *Positive.* Shifting one O1P by 0.9 A gives P-O1P = 1.136 A and is flagged. A
  check never shown to fire is not a validated check.

**The negative is itself a result, and it is the one that matters.** Soultana et
al. report Boltz-1 showing no phosphate distortion on kinase phosphoproteins.
We independently reproduce that on **peptide-MHC**, a different system, a
different scaffold and a different pipeline. So Boltz-1 draws a chemically
correct phosphate -- bonds and angles indistinguishable from ideal -- and still
fails to put P6 anywhere near where the crystal puts it.

**That is the cleanest statement of the mechanism we have, and half of it is
externally citable:** the chemistry is *rendered* correctly and then *ignored
contextually*. The failure is not a broken phosphate. It is a model that can
build the group and cannot use it to decide where the residue goes.

Caveat to keep attached: this is 10 SEP residues in one arm on one scaffold at
one checkpoint. It establishes that distortion is not the explanation here; it
does not establish a general distortion rate for Boltz-1.
