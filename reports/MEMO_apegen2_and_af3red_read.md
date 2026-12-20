# MEMO: APE-Gen2.0 and AF3-ReD, read properly

Both were new to me when they went on the shortlist. Reading them changes what each is *for*,
and one of them stops being a candidate fix at all.

Sources: Ohnuki & Okazaki, *JACS Au* 2026, 6(9):5010–5024, doi
[10.1021/jacsau.6c00596](https://doi.org/10.1021/jacsau.6c00596) (AF3-ReD); Fasoulis, Rigo,
Lizée, Antunes & Kavraki, APE-Gen2.0, 2024,
[kavrakilab.org PDF](https://www.kavrakilab.org/publications/fasoulis2024-apegen2.pdf).
Everything below is from those texts; the AF3-ReD equation numbers are from a render that
did not reproduce two formulas cleanly, so Eqs. 3 and 5 are a reading, not a transcription.

## AF3-ReD: better suited to our sampler than ConforMix, worse suited to our molecule

**It needs no particle resampling.** The repulsion is against structures from *previously
completed* runs, generated **sequentially** — the paper explicitly contrasts this with
Metadiffusion's parallel trajectories. There is no batch coupling, so **no `fk_steering`,
so no conflict with `BOLTZ_KEYED_NOISE`**. This is a real advantage over ConforMix, whose
resampling half is refused outright.

It is also **self-referential, not oracle-guided**: the experimental structure is used only
for evaluation, never in the bias. The first random seed contributes only a membership
filter (Cα with pLDDT > 60; a previous structure joins the repulsion set if it is within
r_cut = 0.5 Å of a first-seed model). So this is the deployable form of the fork I put to
you — the question answers itself in their design.

Mechanics, for the port: the bias enters the reverse-step coordinate update alongside the
score term, `X(t+Δt) = X(t) + η{F(X;σ_d(t),C) + F_ReD(X)}Δt`, η = 1.5. It is on at every
step except the last (`t > t_max − t_lim`, t_max = 160, t_lim = 2.0). The Gaussian width
anneals from σ + t_max down to σ — "analogous to simulated annealing" — with σ tested at
1 Å and 2 Å. The collective variable is Cα-only RMSD with the previous structures
Kabsch-superposed onto the current one during denoising. It changes coordinates only, never
the token conditioning. Cost is negligible: 100 structures in 12 min 24 s vs 12 min 13 s
unbiased.

**The obstacle, and it is specific.** Their fix for the problem they name —

> "Because the denoising process lacks constraints between adjacent atoms, such as covalent
> bonds, raw repulsive forces are not effective at facilitating concerted motions."

— is **not** bond restraints. It is residue-window force smoothing: `F̃_i = −(1/N_i)
Σ_{|j−i|≤n_smooth} ∇_j V` with **n_smooth = 10 Cα**, the smoothed force on each Cα then
applied to every atom of its residue. On a 9–12-residue peptide a ±10-residue window spans
the entire peptide, so the smoothed force becomes a near-uniform rigid translation of the
peptide and the method degenerates. Shrinking n_smooth puts us back in the regime their own
text says does not work. **This is the main technical risk in porting AF3-ReD to a peptide
and it should be sized before any compute is spent**, not after.

Two more things worth having on the record. Their named failure at large bias weight is
"occluded conformations in which helices clash sterically with low pLDDT scores" — i.e.
repulsion buys diversity partly by breaking geometry, and **the paper reports no
stereochemistry or bond-validity metric in the main text**. Our covalent gate would
therefore measure something they did not. And Cα-only biasing is a named limitation: on
Plasmepsin-II it "could not enhance the conformational sampling of the Trp41 side chain."
Our primary endpoint is peptide Cα RMSD, so the restriction is aligned with what we score —
but the phosphate itself would not be driven.

Code: `github.com/OkazakiLab/af3_red`, built on AF3 as of commit 8151373. The article is
CC-BY-NC-ND; the code licence is not stated on the article page. **We would port the
formulation to Boltz, not run AF3** — we do not hold AF3 weights, and the weights licence
would bar using AF3 outputs to train a structure predictor anyway. Reading their code for
the formulation is fine and is the cheap route.

## APE-Gen2.0: not a baseline — a mechanistic negative control

The PTM support is real and covers both our families. Via the PyMOL plugin PyTMS it handles
acetylation, carbamylation, **citrullination**, cysteine oxidation states, di/tri-methylation,
methionine oxidation, nitration and **phosphorylation**, and the paper claims near-native
(≤ 2 Å) conformations for phosphorylated, citrullinated and nitrated peptides within
minutes — against Rosetta FlexPepDock's 10–16 hours, with "no clear winner" on accuracy
across four phospho complexes.

**But read the Methods ordering:**

> "After pMHC complexes are obtained from the peptide threading and RCD backbone sampling
> steps, PTMs are also added to the peptide when applicable."

The modification is **absent during conformational search** and grafted on afterwards. APE-Gen2.0
therefore *cannot*, even in principle, produce a backbone conformation that responds to the
phosphate — the ensemble is generated phospho-blind. That is not a weakness to note in
passing; it is precisely the failure mode we are investigating in Boltz, realised
structurally instead of learned.

**So I would reframe your item 1.** It is not "an independent baseline" and it will not
become a fix. It is the **unconditioned-prior arm**: the answer to "what does a sampler that
provably cannot condition on the modification achieve on our discriminating pairs?" If
APE-Gen2.0 matches Boltz-1 on 7CIQ/7CIR and on the pVIPR factorial, that is strong evidence
Boltz's conditioning contributes little beyond an unconditioned prior — which is a sharper
statement than anything our current arms can make, and it is the one control our design has
never had. That raises its value, it does not lower it.

Three caveats that bear on where it can be used:

- **The OpenMM refinement is phosphorylation-only.** Amber 14SB plus phosaa14SB; "other PTMs
  are not yet supported in the optional OpenMM step." The paper attributes the MolProbity
  separation it observes — phospho structures clean, citrullinated and nitrated ones carrying
  steric clashes, Ramachandran outliers and bad rotamers — to that step. So APE-Gen2.0 is
  weakest exactly where pVIPR lives, and its citrulline structures should not be scored for
  validity against ours without that asymmetry stated.
- **It is template-based**, with an expanded pMHC template database, and the paper notes
  loop sampling wins mainly when the chosen templates have *low* sequence similarity to the
  target. Every pre-cutoff pair in our benchmark is retrievable near-exactly. **APE-Gen2.0
  shares the retrieval confound with Boltz's memorisation question** rather than escaping it,
  and the five post-cutoff records are again the only clean ground.
- **Its anchor module cannot identify secondary anchors in the middle of the peptide** — and
  P5/P6 is where every conformational change we care about happens.

Code: `github.com/anon528/cautious-funicular`. Licence not stated in the paper; to be checked
at the repository before use.

## What this does to the ordering

1. **Potentials on** (running, job 3696434). Unchanged — but note AF3-ReD's own fix for the
   missing-bond-constraint problem was force smoothing, *not* physical restraints, so this
   pilot is the baseline for the comparison, **not** a prerequisite for the port. I had been
   inclined to call it load-bearing; their paper says otherwise.
2. **AF3-ReD-style repulsion, ported to Boltz** — promoted above ConforMix. It avoids the
   resampling conflict entirely, it is self-referential by construction, and it costs almost
   nothing per sample. Gated on sizing the n_smooth degeneracy on a 10-mer first.
3. **APE-Gen2.0 as the unconditioned-prior control** — promoted in *value*, demoted in
   urgency, and restricted to phospho pairs until the citrulline refinement gap is handled.
4. **ConforMix** — demoted. Its distinctive component is the one our sampler refuses, and
   AF3-ReD gets the same effect through a mechanism that does not.
5. **Pair representation scaling** — unchanged, last.
