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

---

# Addendum 2026-12-14: the capacity test comes first, and what measurement it moves

Written after the guidance track reached its conclusion. Two things changed the design.

## A. The defect now has a number, so the objective has a target
`RESULT_the_model_underproduces_the_differential.md`: the ratio |D_A - D_B| / |xa - xb| is

| pair | ratio | cos(D_A-D_B, xa-xb) |
|---|---|---|
| 7ciq/7dyn | **0.13-0.16** | 0.51-0.64 |
| 7ciq/7cir | **0.27-0.32** | 0.09-0.25 |
| 4nny/4nnx (TRAIN) | 0.56-0.59 | **0.92** |
| 3fqt/3fqu (TRAIN) | to measure | to measure |
| controls | 0.80-0.96 | negative, but \|d_xtal\| ~ 0 |

**The model produces nearly the whole differential where the truth is ~0 and a seventh of it where
the truth is 2.3 A.** `L_diff` targets exactly this quantity, so the fine-tune now has a primary
endpoint that is not "lDDT went up": the ratio and the cosine, per pair, against held-out crystals.
Contrast guidance could only scale the differential; it could not fix its DIRECTION, which is why it
failed (cos 0.09-0.25 on 7cir). A paired loss can fix both because it has the paired crystals as
supervision.

## B. Before generalisation, a CAPACITY test: can the loss fit ONE family at all?
A fine-tune that cannot overfit a single family will not generalise, and finding that out costs one
short job instead of a dataset build. This runs FIRST.

**Family: 4nny/4nnx, with 3fqt/3fqu as a second independent replicate.** Both are pre-cutoff, i.e.
already in Boltz-1's pretraining, so training on them creates NO new leakage -- the model has seen
them either way. **The post-cutoff pairs (7ciq/7cir, 7ciq/7dyn, 7rzd/7rzj, 7s8f/7s8a, 7s7e/7s7f)
must not appear in any capacity arm**; deliberately overfitting a pair destroys it as a test pair
permanently, and those five are the only post-cutoff evidence the project has.

### Arms (identical checkpoint, data, step count, schedule; >= 2 seeds each)
| arm | loss | question it answers |
|---|---|---|
| zero-shot | - | the baseline ratio (0.56-0.59 for 4nnx) |
| **A. ordinary FT** | structure loss on both members | does plain fine-tuning fix the differential by itself? |
| **C. differential only** | `L_diff` only | can the paired loss fit the differential at all? |
| **D. both** | structure + `L_diff` | does it need the structure loss to stay physical? |
| **E. sham-pair** | `L_diff` with the partner swapped for an unrelated record | is any gain specific to the real pairing? |

**Arm A is the control Saif asked for and it is the one that can kill the whole idea.** If ordinary
fine-tuning on the same single family moves the ratio from 0.56 to ~1.0, then `L_diff` is
unnecessary machinery and the differential was never the bottleneck -- just undertrained weights.

### Pre-registered readings
* **A ~ C ~ D all reach ratio ~1.0** -> the differential is not a distinct capability; drop `L_diff`,
  pursue ordinary fine-tuning, and say so plainly.
* **C and D reach it, A does not** -> the paired loss is doing real work; proceed to generalisation.
* **None reach it** -> the architecture cannot represent a 1.7 A state-dependent rearrangement for
  this input; stop the track and report that, which is a publishable negative given how much of the
  field assumes conditioning is sufficient.
* **E matches C** -> the gain is from extra gradient steps on these coordinates, not from pairing.
  This is the arm that catches the failure mode the sham control caught for parent typing.

### Endpoints, fixed now
1. **Primary: the differential ratio and cosine** on the trained family, and on a held-out
   *conformation* of it where one exists.
2. Per-state peptide-CA RMSD to each crystal -- must not degrade by more than 0.10 A.
3. Full displacement-vector RMSE against the zero-motion baseline
   (`scripts/analysis/displacement_vector_error.py`) -- the metric that exposed the guidance result,
   applied from the start this time rather than after publication.
4. Chemical validity and chi1 staggered-well occupancy, as training-time monitors.
5. **The null value of every criterion, computed on the zero-shot arm, printed in the same table.**
   Required by the rule added after the specificity criterion turned out to be passed better by
   doing nothing (RETRACTION_geometry_and_specificity_evidence.md).

### Why this is cheap
One pair, two members, a few hundred steps, no MSA build (both records' features are already cached
in `$WORK/ct_feats`), no dataset construction, no cluster splitting. The entire capacity question is
answerable before any of section 7's data work begins.

## C. Order of work, replacing section 7's ordering
1. Implement `phospho_mask` + three zero-init layers, with the step-0 bit-identity test and the
   mask-ignored / wrong-residue mutants. **No GPU.**
2. Implement `L_diff` with a unit test on synthetic coordinates where the correct gradient is known
   analytically, plus the shared-atom and groove-frame alignment it depends on.
3. **The capacity test above.** One short job.
4. Only if it passes: section 7's data work, leave-protein-out splits, generalisation.

## D. Addendum 2026-12-14: two traps in Boltz's own training path

Read from `boltz-src/src/boltz/model/modules/diffusion.py:1048` (`AtomDiffusion.forward`) and
`model.py:527` (`training_step`) before writing anything against them.

**Trap 1: `AtomDiffusion.forward` samples its own sigma and its own noise.**
`sigmas = self.noise_distribution(...)` then `noise = torch.randn_like(atom_coords)`. A paired
step that just calls `forward` twice gets two different noise levels and two unrelated noise
draws, so the difference of the two predictions would be dominated by that, not by the
conditioning. `L_diff` REFUSES unequal sigmas, which catches half of it; the other half
(same sigma, different noise) is silent. **The paired step therefore calls
`preconditioned_network_forward` directly** with coordinates this project noised itself, and
reuses `src/keyed_noise.py` so the SHARED atoms receive bit-identical noise keyed on atom
identity while the four phosphate atoms, which exist in only one member, get their own.
This is the same discipline the guidance work needed, and the machinery already exists and is
tested.

**Trap 2: `center_random_augmentation` rotates and translates the true coordinates before
noising.** Called once per `forward`, with its own randomness. Two members would be augmented
into two different frames, and their coordinate difference would be a random rigid motion plus
the conditioning effect -- with the random part far larger. Nothing in the loss can detect
this, because a rigid difference looks exactly like a large conformational one. **The paired
step must apply ONE augmentation to both members, or none.** `L_diff`'s frame arguments align
the two TRUTHS on shared receptor atoms, which absorbs a rigid difference between crystals;
they do not absorb a rigid difference between two augmentations of the same prediction, and
they are not meant to.

Both traps share a shape: a function that silently supplies its own randomness is safe when
called once and wrong when called twice on things meant to be compared. The guidance work hit
the same shape with per-sample noise; this is its second instance, so it belongs in the run
hygiene ledger rather than only here.

---

# Addendum 2026-12-14 (second): endpoints reordered, and the mask made a real factor

Two changes on Saif's instruction, both of which alter the pre-registration above. Recorded
here rather than edited in silently.

## 1. The primary endpoint is NOT the differential ratio
| | endpoint |
|---|---|
| **PRIMARY** | **full-vector displacement error** of the predicted state change against the crystal state change, judged against the **zero-motion baseline**; and **per-state peptide RMSD** to each crystal |
| **SECONDARY** | the differential ratio \|D_A-D_B\|/\|xa-xb\| and its cosine |

Section A of the first addendum made the ratio primary. That was wrong for the same reason
the guidance track failed: **the ratio is a one-axis summary, and a large ratio pointing the
wrong way is worse than no motion at all.** Contrast guidance scored 8-18% "recovery" on
7ciq/7cir while its full-vector error was 2.29-2.63 A against a zero-motion baseline of
1.843 A -- worse than predicting the peptide does not move
(`RESULT_displacement_vector_error.md`). A fine-tune optimising `L_diff` could reproduce
that exact failure, inflating the differential in a direction that is still wrong, and the
ratio would applaud. The displacement error cannot be satisfied that way, and per-state RMSD
catches the other cheat: getting the DIFFERENCE right by making both structures worse.

Every trainer row now prints `disp_err`, the `zero_motion` baseline and whether it beats it,
plus `rmsd_A` and `rmsd_B`, before the ratio. **Beating zero-motion is the minimum bar**, not
a good result.

## 2. The mask is now a factor; it previously was not
`PhosphoConditioning` existed and was tested, but **was never attached to the model**, and
the arms varied only the loss -- `both` meant structure+`L_diff`, not mask+`L_diff`. The
mask's contribution was therefore not estimable from any contrast in the design. Fixed: it
is attached through forward hooks on `input_embedder` and `rel_pos` (replacing the attribute
would drop those submodules' parameters out of `model.parameters()` while everything still
ran), and the arms are a genuine 2x2.

| arm | mask | L_diff | what it is for |
|---|---|---|---|
| `zeroshot` | - | - | the null, measured without any optimiser step |
| `ft` | - | - | ordinary fine-tuning: **the arm that can kill the idea** |
| `mask` | **y** | - | the mask alone |
| `diff` | - | **y** | the loss alone |
| `both` | **y** | **y** | the interaction |
| `sham` | y | permuted | specificity |

Six contrasts follow: `mask-ft` (mask alone), `diff-ft` (loss alone), `both-mask` (loss given
mask), `both-diff` (mask given loss), `both-ft` (together, which need not equal the sum),
`sham-both` (specificity). Each is reported beside **2x SE of its own difference**, because
a contrast of -0.010 A is not an effect merely for being negative.

## 3. Structure loss is in every trained arm
A differential-only objective is free to wreck both structures provided their difference is
right. `L_diff` is therefore always added to Boltz's own structure loss, never used alone,
and per-state RMSD is a primary endpoint so that trade is visible if it happens.

## 4. Addendum: the mask needs its own specificity control, and shifting it is subtler than it looks
`sham` controls the LOSS (permuted target differential) but nothing controlled the MASK.
Phospho-Tune's own control is the one to copy: move the flag two residues and see whether the
model modifies the wrong serine. Added as arm `maskshift`.

**Shifting by two TOKENS does not do that.** Boltz tokenises a non-standard residue one token
per ATOM, so SEP occupies ten consecutive tokens -- 376-385 in 4nnx, 377-386 in 3fqu. A
token-wise shift of 2 gives 378-387, of which **eight still flag the real phosphoserine**: the
control was 80% a copy of the thing it controlled for. Every synthetic test passed, because
the test fixture gave each residue a single token; only running it against a real feature file
showed it.

The shift is now by RESIDUE, flagging every token of the target residue: 4nnx moves res 3 ->
res 5, 3fqu res 4 -> res 6, disjoint from the real mask and inside the same chain in both. It
does NOT preserve the token count -- the target is a standard residue with one token where SEP
has ten -- and that is the right property to give up: a control pointing at the wrong residue
with the wrong token count is still a control; one pointing at the right residue is not. A
chain with no shiftable residue raises rather than returning an empty or overlapping mask,
which would silently make the arm a duplicate of `ft` or of `mask`.

### Final arm list
`zeroshot`, `ft`, `mask`, `maskshift`, `diff`, `both`, `sham` -- a 2x2 in (mask, loss) plus the
null and one specificity control for each factor.

## 5. Addendum: the endpoint had to be measured at FIXED sigmas
The first real selftest step printed

    [step 0] sig=0.172 loss=0.7233 | PRIMARY disp_err=0.120 (zero=2.371 BEATS)
             rmsdA=0.140 rmsdB=0.143 | ratio=0.979 cos=+0.999

and every number in it is too good. The sampled ensemble's displacement error on this family
is 0.94 A and its differential ratio 0.56-0.59; this says 0.120 A and 0.979. The cause is the
sigma: training draws it per step from the model's own noise distribution, and this step drew
**0.172**, where the denoiser is handed a near-noiseless structure and reproduces anything.

Measuring the endpoints at the training sigma would have made the arms differ by **which
sigmas they drew** as much as by their weights, and averaging 200 random draws does not fix
that -- it just adds variance. The job was cancelled before any arm trained.

The cross-arm endpoint is now a **fixed ladder**: sigma in (0.5, 1, 2, 4, 8, 16, 32, 64) with a
fixed noise salt that is deliberately NOT seed-derived, run before and after training. Every
arm and every seed sees identical inputs, so two arms' ladders differ only by their weights.
The summary band is sigma >= 4: below ~2 A of noise every arm looks identical, so averaging the
whole ladder would dilute a real difference toward zero.

Two guards in `report_capacity.py`:
* the `before` column must be IDENTICAL across arms (same checkpoint, same inputs). Any spread
  is reported as a bug rather than a result. Verified to fire on a 5% perturbation.
* if `ladder` is absent from a trainlog, the report says in full that nothing below can
  compare arms, rather than printing the per-step table as though it could.

The per-step rows remain in `log` as a training trace and `trainlog.json` now carries an
`endpoint_note` saying so, so a later reader cannot mistake them for the comparison.

### What the ladder covers, and what it does not
The hydra preset samples with the Karras schedule, sigma_min=0.0004, sigma_max=160, rho=7.
Over a 200-step trajectory the steps fall:

| sigma band | steps | share |
|---|---|---|
| 0.0 - 0.5 | 67 | 33.5% |
| 0.5 - 2 | 22 | 11.0% |
| 2 - 4 | 14 | 7.0% |
| 4 - 8 | 14 | 7.0% |
| 8 - 16 | 16 | 8.0% |
| 16 - 32 | 18 | 9.0% |
| 32 - 64 | 19 | 9.5% |
| 64 - 160 | 30 | 15.0% |

**THESE FIGURES ARE WRONG -- see the CORRECTION in
RESULT_the_differential_is_lost_at_high_noise.md.** They omit `sigma_data = 16`, so the
schedule below is understated 16-fold; the sampler runs 2560 down to 0.0064, the ladder
covers 35% of steps not 85%, the reported band covers 23% not 48.5%, and 48.5% of steps sit
ABOVE sigma 64 unprobed. The table is left here as written so the error is legible.

So: the ladder (0.5 to 64) probes **85% of the trajectory's steps**, and the reported band
(sigma >= 4) covers **48.5%** of them -- which is what justifies that band rather than taste.
A third of the trajectory sits below sigma 0.5, and that is precisely the region where the
first selftest's 0.120 A came from; it is in the ladder for contrast but out of the band.

**Stated limitation: the top 15% of steps, sigma 64 to 160, is NOT probed.** The ladder stops
at 64. That region sets global placement rather than peptide conformation -- at sigma 128 the
input is essentially noise -- so it is the least informative band for a differential question,
but it is a gap and not a deliberate exclusion on evidence. It was left as it is because the
run was already restarted once for the sigma problem and a second restart costs more than the
band would tell us. If an arm's result turns on high-sigma behaviour, extend LADDER and re-run
rather than reasoning about it from the bands that were measured.

## 6. The factorial design, verified at step 0 on the real model
Every arm's first step draws the same sigma (0.172) with the same noise, so the step-0 losses
are directly comparable and the design's own assumptions are measurable rather than assumed:

| arm | step-0 loss | what it proves |
|---|---|---|
| ft | 0.7233 | the reference |
| mask | **0.7233** | the mask conditioning is EXACTLY inert at initialisation |
| maskshift | **0.7233** | so is the shifted-mask control |
| diff | 0.7281 | L_diff = 0.0048 on top of the structure loss |
| both | **0.7281** | identical to `diff`, confirming the mask adds nothing at step 0 |
| sham | 4.2192 | the permuted target gives L_diff = 3.4959, **728x** the true one |

`ft == mask == maskshift` to four decimals is the zero-init guarantee holding on the real
model, not just in `assert_inert`'s synthetic check: at step 0 the mask arms ARE the plain
fine-tune, so anything they do later is attributable to what the conditioning learned.
`diff == both` says the same from the other side. And `sham`'s 728-fold larger loss confirms
the permutation is a genuinely wrong target rather than a near-miss.

### An implication worth acting on
**L_diff at sigma 0.172 is 0.0048 -- effectively zero.** That follows from the ladder: at low
noise the model already reproduces 97% of the differential, so there is almost nothing for the
paired loss to correct. The differential gradient therefore comes almost entirely from
high-sigma steps, and the sigma distribution puts **33.5% of draws below 0.5**. A third of the
200 steps contribute nearly nothing to the differential objective, so the effective number of
informative steps is closer to 130 than 200.

That is not a defect -- the structure loss is still doing work at every step, and it has to be
present (a differential-only objective is free to wreck both structures). But if `diff` or
`both` shows a weak effect, "too few informative steps" is a live explanation before "the
mechanism does not work", and the cheap test is a sigma-biased sampler rather than more steps.

### A caveat that must be settled BEFORE the mask factor is interpreted
At step 10 (sigma 5.639, same noise for every arm) the losses are:

    ft 0.4759    mask 0.4759    maskshift 0.4759    diff 0.8635    both 0.8634    sham 3.0308

`ft`, `mask` and `maskshift` are still identical to four decimals after ten optimiser steps.
`diff` and `both` have just separated, by 0.0001.

The conditioning is zero-initialised and trained at lr=1e-5. Its gradient is non-zero -- the
weights do move -- but over 200 steps they may only reach a magnitude too small to change the
output measurably. **If that is what happens, `mask == ft` at the end is NOT evidence that the
phospho mask is useless.** It is evidence that the conditioning did not leave its initialisation,
which is a statement about the learning rate and the step count, not about the mechanism.

The two readings are distinguishable, and the check is direct: the saved `final.ckpt` contains
`phospho_conditioning.*`. **Before reporting the mask factor, load each mask arm's checkpoint
and report the weight norms.** If they are at ~1e-3 of the surrounding layers' scale, the mask
factor is a null BY CONSTRUCTION and the correct report is "untested at this learning rate",
with a re-run at a higher lr for the conditioning parameters only (a separate param group) as
the actual test. If they are substantial and the arm still matches `ft`, the mask genuinely
does not help.

Noted here before the numbers arrive, so the distinction cannot be made to fit them.

Also measurable from the same lines: at sigma 5.639 the differential loss is
0.8635 - 0.4759 = **0.3876**, against 0.0048 at sigma 0.172 -- an 80-fold difference. The
paired objective's gradient really does live almost entirely at high sigma.

### Turning the mask null into a determinism check
If the conditioning never leaves zero, the seven arms collapse to four distinct configurations
with accidental replicates:

| configuration | arms | n |
|---|---|---|
| no training | zeroshot | 1 |
| structure loss only | **ft, mask, maskshift** | **3** |
| structure + true differential | **diff, both** | **2** |
| structure + permuted differential | sham | 1 |

The replicates are not waste. `ft`, `mask` and `maskshift` ran in separate SLURM tasks, on
separate GPUs, from the same checkpoint with the same seed -- and their step-0/10/20/30/40
losses are bit-identical. **If their ladder `after` values are also identical, the whole
pipeline is deterministic across tasks and the 2x2 contrasts are measuring weights and nothing
else. If they differ, something is non-deterministic and every contrast in the table is
suspect at that magnitude.** That is a stronger check than the `before`-column identity test,
which only shares a checkpoint, not a training run.

So the reporting order gains a step, before any contrast is read:
1. conditioning weight norms -- is the mask factor a null?
2. **do the accidental replicates agree?** -- is the pipeline deterministic across tasks?
3. the `before` column -- identical across arms, as the same checkpoint requires
4. only then the contrasts, with `diff - ft` (n=2 vs n=3) as the live comparison
5. sampled evaluation with chemistry on anything that moved

Step 2 also gives the first honest error bar on this experiment: the spread among three
identically-configured arms IS the measurement noise, at this seed, for this pipeline. Every
contrast must clear it. Without the accidental replicates there would be no such estimate from
this run at all.

### The ladder may not predict the sampled result at all
The basin scan (`PROPOSAL_two_stage_state_transfer.md`) measured something that changes how the
capacity test's own endpoint should be read: re-noising the model's prediction to sigma 5.2,
54.6 or 2560 and denoising again returns pepCA 0.930, 1.102 and 0.976 -- the same answer within
SE from any starting point. **The sampled output is remarkably insensitive to perturbation.**

The ladder measures ONE denoising step from a known noise level. The sampled result is 200
chained steps whose fixed point is evidently robust. Those are different quantities, and a
model whose single-step denoising improves at sigma 16 may still land on the same attractor,
because the attractor is a property of the chain rather than of any one step.

So the honest status of the two endpoints:
* **The ladder is a TRAINING DIAGNOSTIC.** It says whether the objective moved the denoiser,
  at which noise levels, and by how much. That is exactly what is needed to tell `diff` from
  `ft` and to tell a trained conditioning from an untrained one.
* **The sampled evaluation is the RESULT.** Whether the fine-tune changes what the model
  actually predicts can only be measured by sampling, and it carries the chemistry column that
  the ladder cannot.

A ladder gain with no sampled gain is therefore a coherent and quite likely outcome, not a
contradiction: it would mean the objective moved the denoiser without moving the attractor. If
that happens, the conclusion is NOT "the fine-tune does nothing" -- it is "200 steps at this
learning rate move the denoiser but not the fixed point", and the next test is more steps or a
higher rate, not a different objective.

Written before the arms report, so a ladder-only gain cannot be presented as a result and a
ladder-only null cannot be presented as a refutation.

### Two determinism gates, answered before the arms finished
Running `report_capacity.py` against the one completed arm (`zeroshot`, job 3679328 task 0):

1. **`zeroshot`'s ladder change is EXACTLY +0.000** (before 1.559, after 1.559). That arm takes
   no optimiser steps, so its two ladders are the same weights measured twice. Zero to three
   decimals means the ladder is deterministic WITHIN a job -- no dropout mask, RNG draw or
   non-deterministic kernel is leaking into the measurement. Any change reported for a trained
   arm is therefore the weights.
2. **The `before` value, 1.559, matches the smoke run's band mean exactly** (job 3679318, a
   different job on a different GPU, reported `band sigma>=4 mean: 1.559`). So the ladder is
   reproducible ACROSS jobs as well as within one.

Also checked: the 7 selftest directories are excluded by prefix (`[skip] 7 selftest run(s)
excluded`), and absent arms print `[arm missing]` in every contrast row rather than being
silently dropped -- the failure mode that would otherwise turn a 3-arm table into a plausible
7-arm one.

### One correspondence worth noting, post-hoc
`zeroshot`'s ladder differential ratio over the sigma >= 4 band is **0.551**. The 200-step
sampled ensemble produces **0.56-0.59** of the 4nnx differential
(`RESULT_the_model_underproduces_the_differential.md`). The band chosen for reporting therefore
reproduces the sampled ensemble's ratio to within a hundredth, from single denoising steps.

This is POST-HOC -- the band was chosen as "the region where the deficit is", not fitted to this
number -- so it is support for the band being the right place to look, not evidence for
anything else. It does NOT rescue the ladder as a predictor of sampled behaviour: the basin
result still says the attractor is robust, and a ratio matching at the band level says nothing
about whether a CHANGE in the band propagates to a change in the attractor.
