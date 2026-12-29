# Every experimental direction tried, and where it landed

One line per direction, with the number that settled it. Written 2026-12-12.
**Nothing here has been sent to Ernest or Dima.**

Legend: **DEAD** = refuted, don't revisit · **LIVE** = survived audit ·
**BLOCKED** = not refuted, can't run · **OPEN** = built, not yet run

---

## 1. Chemical substitution

| direction | verdict | the number |
|---|---|---|
| Phosphomimetics (Asp/Glu at P4/P6) | **DEAD** | Every mimic's projection on the crystal's own displacement is **negative** — they move *away* from the phospho deposit. `asp6` [−1.399, −1.014], `asn6` [−2.669, −1.861], `ala6` [−1.563, −0.975]. n=20, OXT-controlled in two typing conditions. |
| Real phosphorylation at P6 (`sep6`) | **LIVE** | **+0.94 to +1.20** toward the deposit, CI excluding zero in both typing conditions. Survived the OXT control and the backbone-integrity gate (0/20 severe in `prune`, max deviation 0.079 Å — cleaner than `ala6`'s 0.125). |
| Double phosphorylation (`sep4_sep6`) | **DEAD (unbuildable)** | 15/20, 18/20, 9/10 and 6/10 samples carry a **severe peptide-bond defect** across four conditions including both potentials-ON runs. Two phosphates on one 10-mer is beyond what this model builds. All figures from it retracted. |

## 2. Distance restraints (Protenix atom-contact channel)

| direction | verdict | the number |
|---|---|---|
| Oracle — crystal's own three distances (`tri_v2`) | **LIVE, but a ceiling not a method** | Phosphorus 2.725 → **1.659 Å**. The demand was the answer. |
| Single pair from published prior knowledge (`g63_prior`) | **LIVE** | ~−0.4 Å, content-driven. |
| **Best single pair (`g63_invariant`, P4 OG–Arg62 CZ)** | **LIVE — strongest surviving positive** | **−0.536 / −0.545 Å, both seeds = +18.7% of the phosphorus error** [+8.4, +27.1]. Beats its own sham, so content not presence. |
| Symmetric target (`g63_czsym`, P–CZ) | **LIVE** | −0.417 / −0.425 Å, p=0.026 / 1.5e-4, = **+14.5%**. Pre-registered and confirmed. **Never beats `invariant`** at either seed. |
| Six stacked pairs (`stack6`) | **DEAD** | vs free: nothing (p=0.90/0.92). **vs the single pair: +0.557 / +0.532 Å WORSE, p=8.3e-4 / 3.2e-5.** A demand the model already meets dilutes one that works to zero. |
| chi1 torsion via intra-peptide pair | **BLOCKED, not refuted** | Intra-chain pairs are refused by `constraint_featurizer.py:80`. Untested. |
| **P6/P7 restraints — the positions that actually move** | **OPEN** | Never run before today: `position1` was **hardcoded to 4**, so every arm in the project restrained the one position whose backbone is state-independent (0.23–0.30 Å by every reference). Redesigned after audit: window halved, dead arm dropped, 40 samples instead of 50. |
| **On the goal metric, peptide Cα RMSD** | **ALL DEAD** | **Nothing** moves it — not one pair, not six, not the oracle (+14.0%, p=0.58). |

## 3. Sampling and selection

| direction | verdict | the number |
|---|---|---|
| More samples / best-of-N for the phosphate | **DEAD** | **0 of 200 samples** under 2 Å. Arg62 misplaced 4.80 ± **0.076** Å over 20 samples × 2 seeds. There is no good mode to find. |
| Confidence reranking | **DEAD** | Rank-1 pose was **1.96 Å wrong** and scored 49 kcal "better". Anti-correlated with truth. |
| **Selection for the BACKBONE** | **LIVE, and the best unexploited lever** | 65% of samples already meet the bar; **a perfect selector is worth −49% on P6/P7 error**. Open question: does any computable score find the good mode? |

## 4. Training

| direction | verdict | the number |
|---|---|---|
| Whole-model fine-tune | **DEAD** | Made chi1 **worse** — and it was trained on 7DYN, so it failed to reproduce a target it had been shown. |
| **Fine-tuning as an evaluable experiment** | **BLOCKED** | **Every one of 18 phospho structures is in TRAIN; the 71-record test set contains none.** All nine structures of both target families are in train. Any gain on 7DYN is indistinguishable from memorisation. |
| Phospho data volume | **context** | 18/1084 structures (1.7%) carry SEP. **TPO: zero. PTR: zero.** 10 sequences appear in both states, so the state contrast exists — ten times. |

## 5. Model internals

| direction | verdict | the number |
|---|---|---|
| **Token-vocabulary inspection** | **SUPERSEDED (2026-12-27)** | 33-entry vocabulary, no SEP/TPO/PTR, res_type UNK for a phosphoserine -- true, but NOT the root cause. `RESULT_there_is_no_phospho_token.md` itself retracts that framing at its own L186-194 ("nothing established causation... withdrawn"). The real picture: a coarse res_type=UNK channel COEXISTS with atom-level retokenization (9->18 tokens per peptide) that carries the real, causally-shown signal -- `RESULT_phosphorylation_retokenises.md` and the trunk-patching sufficiency result (`RESULT_trunk_patching_produces_the_differential.md`, independently confound-audited 2026-12-27, no coordinate leak or skip-connection bypass found for that experiment as run). Two channels, not a contradiction; this row described the wrong one as "root cause." |
| Embedding-distance experiment | **SUPERSEDED** | Unnecessary — there is no phospho embedding to measure the distance of. |
| Parent typing (`treatment` / `sham`) | **DEAD AS IMPLEMENTED** | **Detaches the phosphate: OG–P 3.9–4.2 Å against a 1.54 Å bond, 120/120 samples.** Typing the residue standard collapses its 10 atoms to one token, so every internal bond becomes a self-loop and OG–P survives only in a potentials term `--no_potentials` disables. |
| Potentials ON | **PARTIAL** | Rescues the phosphoester (0/10 detached) but **not** the backbone (9/10 severe). Two independent defects. |
| **`type_only`** — parent token with `is_standard=False` | **OPEN, and the experiment the hypothesis actually names** | Keeps per-atom tokens and the bond graph, so only the identity channel changes. One line. Not yet built. |
| Boltz-2 / newer checkpoints | **DEAD, answered free** | Identical 33-token vocabulary, identical parse path. Upstream has not fixed it. No run needed. |

## 6. Physics

| direction | verdict | the number |
|---|---|---|
| AMBER phospho parameters for OpenMM | **RESOLVED (this session, `841732e`/`272b111`)** | `phosaa10.xml` doesn't ship, but `forcefields/phosaa14SB.xml` + `ff14SB_bare.xml` (bare legacy atom-type names, matching phosaa14SB.xml's own SEP template) do the job -- `openmm_minimize.py` minimizes 7CIR crystal truth and a predicted sample from ~1.2e7 to ~-9000 kcal/mol. |
| Explicit solvent (a real water box, PME) | **STILL OPEN, NOT the same thing as the row above** | `openmm_minimize.py` has no `addSolvent`/PME/water of any kind -- confirmed by grep, zero matches. It minimizes in VACUUM with the now-working phospho force field. Conflating "phospho parameters exist" with "explicit solvent is built" was this row's original error; they are two different capabilities, only the first is done. |
| "Missing water explains it" | **DEAD — refuted twice** | Saif's objection: water is absent for *every* residue, so it cannot explain a phosphate-specific failure (ordinary SER chi1 is +0.026 Å under identical conditions). And my pre-registered prediction failed: the model puts the phosphate **farther** from protein with **fewer than half** the crystal's contacts (2.0 vs 5) — it under-coordinates rather than substituting. |

## 7. What the problem itself turned out to be

| finding | the number |
|---|---|
| **The goal metric is inside crystal noise** | Same-state deposits — identical peptide, identical phosphorylation, different crystal — differ by **0.287–0.870 Å** peptide Cα (mean 0.677). **GOAL.md asks for ≤0.66.** Two deposits differing *in state* agree to 0.084 Å while two in the *same* state differ by 0.870. |
| **The phosphate reference is itself uncertain** | 7DYN phosphate B-factors are **2.1× the structure mean** (mean 59.3, max 86.4) → **~0.87–1.05 Å RMS** positional uncertainty. Two related deposits model it at **fractional occupancy** (0.2–0.8) — multiple positions, no single answer. |
| **Capacity vs assignment splits by feature** | Backbone: capacity present (65% good), selection fails → **assignment failure**. Phosphate: 0/20 under 2 Å, oracle buys 18% → **generative failure**. One cause (state = UNK), two symptoms, depending on whether the feature exists unconditionally. |
| **P4 is the wrong position** | P4 backbone moves **0.23–0.30 Å** by every reference pair. The response is at **P6 (6.77 Å, 7CIR→7DYN)** and P7. The deposition authors themselves report no significant difference between SON and singly-phosphorylated pSON. |
| **The system is near worst-case** | Weakly-binding doubly-modified +5-charge 10-mer on HLA-B*27:05 (atypical allele), bulging centrally at P5–P7 — exactly where the model fails. |

---

## The three things worth doing next

1. **Hold out phospho structures** (`3fqr`, `3fqu`, `3fqx`, `5ieh` — unrelated families with paired unmodified partners). Costs 0.4% of training data; turns an unmeasurable experiment into a measurable one. **Nothing else should precede it.**
2. **`type_only`** — give identity a channel without breaking the molecule. One line, with the validity gate wired in.
3. **A selector for the backbone** — worth −49% on P6/P7, needs no retraining, and is the only lever that attacks the half of the problem that is a selection failure.

## Standing caveats on everything above
- **All chem-intervention runs are single-sequence (no MSA).** Contrasts are internally valid; the regime differs from the restraint work, which verified `N_msa 12424`.
- One deposit (7DYN) as the target throughout; n=10–20 per arm.
- Two floors must travel with every number: **0.29–0.87 Å** on peptide Cα (crystal form) and **~0.9 Å** on the phosphate (B-factors).

---

## Added 2026-12-13

| direction | verdict | the number |
|---|---|---|
| **Matched-noise state contrast** (`keyed_noise`) | **LIVE — an instrument, not a fix** | Validated: inert when off (21/21 bit-identical), deterministic (21/21), gate live (0/21 identical). Shrinks the paired estimator's spread 2-8x. Revealed that the old 0.4% baseline for 7ciq/7dyn was a noise floor: matched-noise 50-sample gives 8.5% (ungated). |
| **Chemical-validity gating of the eval path** | **LIVE — changes how everything is read** | The gate could not read eval dumps until today. `pb_off` is 115/210 intact; bonds touching a modified residue out of window 30.0% vs 5.1% in the same records (11/11, p=0.0010). 7ciq/7dyn has 0 valid sample pairs. Mechanism unestablished. |
| **Training-set membership of the benchmark** | **LIVE — a constraint** | 12/21 records predate Boltz-1's 2021-09-30 cutoff, split by family. The one working pair (4nny/4nnx) is a training pair; both worst families are post-cutoff. |
| **Parent typing of per-atom tokens** (`atom_parent_typing`) | **DEAD** | Bond violations at modified bonds 33.3% -> 70.0%; the WRONG residue (TRP) does the same, 65.9%. Intact 554 -> 364/365 of 1050. Not conformationally better than `off`; controls move more. |
| **Frame fix** (backbone frames by atom name) | **DEAD before building** | Frames never enter structure prediction, only the confidence heads. Real consequence is that confidence ranking is blind at the phosphosite. |
| **Contrast guidance** (amplify D_B - D_A at the same x_t) | **DEAD as a fix; a real finding** | Pilot GO. Amplification w=1/2/4: post-cutoff recovery 7%->24% (7ciq/7cir), 9%->23% (7ciq/7dyn), but intact samples 36% -> 14/8/6% and controls move (ratio 2.41->1.83). High-sigma window (sigma>=30) keeps chemistry (30-36%) and loses the gain. Evidence the state signal exists for unseen families; no training-free route turns it into a valid structure. |
| **Phospho-mask feature + paired contrast fine-tune, on a wider PDB pair set** | **ACTIVE TRACK, independent of guidance** | CORRECTED 2026-12-13: I had attributed the mask/extra-block/loss-mask architecture to AF3-p and read its small non-significant gain (73% vs 70%, p=0.32) as evidence against fine-tuning. Both were wrong. **AF3-p (Ramasamy et al.) is plain AlphaFold3 given phosphorylated inputs, not a fine-tuned model**, so its result says nothing about targeted fine-tuning. The architecture is **Phospho-Tune** (bioRxiv 2024.02.29.582580): an AlphaFold-multimer fine-tune with three new input-embedding layers (one into the single representation, two into the pair representation) driven by a phosphorylation mask. See `PLAN_finetune_track.md`. |

| **C-N bond projection on amplified guidance** | **PARTIAL: passes its gate, fails a broader check** | w=2 + C-N projection: intact 8% -> 84%, touching C-N violations 69% -> 0%, gated post-cutoff gain 7ciq/7cir 0.15 -> 0.42 A, 7ciq/7dyn 0.29 -> 0.40 A (sign p 0.0002-0.0003). But omega<150 deg in 58% and CA-CA out of range in 87% of samples (unguided 2% / 32%); projection does not touch either. See RESULT_bond_projection_fixes_the_gate_not_the_backbone.md. |
| **Rigid removal + phosphate carry (Saif's hypothesis)** | **FAILS as built; cause unknown** | Phosphate-left-behind is small in final structures (O-P fine at w=2 without carry); carry makes O-P max 37 A, 42-51% outside. Not separated from rigid removal. |
| **Adversarial audit (2026-12-14)** | **8 findings, 2 block conclusions** | "Intact" ignores N-CA/CA-C/CA-CB at the SEP residue (p2cn: 113/210 "intact" fail a wider check); carry runaway is likely a no-restoring-force random walk; gated tables asymmetric; carry test cannot detect index mix-up. See ERRATA in RESULT_bond_projection_fixes_the_gate_not_the_backbone.md. |
| **Rigid peptide-plane projection (w=2)** | **PASSES its gate; side chain still broken** | omega>150 deg and CA-CA in range in 100% of samples, intact 66%, gain kept (7ciq/7cir 0.396, 7ciq/7dyn 0.410). Residue-wide check still fails 65% (CA-CB 58%). Carry confirmed as O-P runaway (p2plc). RESULT_peptide_plane_projection.md |
| **Whole modified-residue projection (bonds + angles, torsions free), w=2** | **BEST SO FAR; one independent criterion fails** | Passes accuracy (worst RMSD +0.185 A), gain (0.337/0.378 A = 18%/16% of crystal), specificity (2.90x) and clashes (75% vs 77%); C-N 0% out, CA-CB/CB-OG/O-P clean, omega and CA-CA clean. FAILS torsions: chi1 staggered-well share 40% vs 54% unguided -- guidance strains the rotamer and no bond/angle projection can fix it. w=4 fails accuracy and clashes. RESULT_whole_residue_projection.md |
| **Per-step projection trace (sigma x atom class)** | **DIAGNOSTIC: redirects the schedule question** | 82-86% of correction is above sigma 3 in every arm INCLUDING unguided, so "early" is the noise schedule, not guidance. Against the denoising step the projection is 1-4% at high sigma and 55% (w=2) / 94% (w=4) below sigma 0.1. Guidance-induced excess peaks relatively at sigma 0.1-0.3 (3.8x / 6.8x backbone). Phosphate is the biggest absolute correction and the least guidance-amplified (1.1-1.3x); backbone the most (4.1x). Receptor untouched. Implies tapering guidance OFF below sigma ~1, not delaying it. RESULT_projection_trace_by_sigma.md |
| **Seed replication of w=2 + whole-residue projection** | **PARTIAL: one post-cutoff pair is seed-fragile** | 7ciq/7dyn holds at 3 seeds (0.378/0.560/0.448 A, all above bar). 7ciq/7cir gives 0.337/0.302/**0.155**, the last below bar with 28/50 directional agreement (p=0.24, chance). Chemistry, geometry, accuracy and specificity replicate at every seed; the chi1 staggered-well failure also replicates at every seed. Same family and same partner for both pairs, so the failure is not family or partner. RESULT_replication_seeds.md |
| **Does unguided conditioning signal predict gain?** | **NO -- hypothesis contradicted** | 7DYN is doubly phosphorylated (SEP4+SEP6) vs 7CIR singly: confirmed. But 7cir has the LARGER unguided \|dpred\| (0.90-0.96 vs 0.53-0.55) and the smaller, fragile gain, so the hypothesis runs backwards. r=+0.19 among responsive pairs (n=6); the +0.81 across all pairs is control-vs-responsive collinearity, not signal. Largest gain overall (4nnx, 78% recovery) is training data. RESULT_does_conditioning_signal_predict_gain.md |
| **4no0/4no2 as a replication target** | **RETIRED: confounded, not repairable** | 4NO0 is an MHC-peptide-**LILRB1** complex; 4NO2 is MHC-peptide alone. Its 2.540 A displacement (largest in the benchmark) mixes phosphorylation with inhibitory-receptor binding. Re-featurising 4no0 without the receptor would satisfy the shared-atom guard while leaving the crystal target confounded. Benchmark responsive count drops 4 -> 3. No published number affected (the guard always refused it). ERRATUM_4no0_is_a_receptor_complex.md |
| **Amplification, tested on SIGNED projection (corrects the row above)** | **SUPPORTED, and it reframes specificity** | w=2 gives a near-constant multiple of the same pair's w=0 signed projection: 2.3-3.0x for post-cutoff pairs at every seed, 1.4-1.5x for 4nnx. Controls are amplified 2.6-6.4x in the WRONG direction, so the specificity ratio is guidance scaling a distinction the unguided model had already made. Guidance also raises mean/SD, so it adds coherence, not only scale. 7dyn beats 7cir on directional agreement (74-80% vs 58-74%) and SNR at every seed, so double phosphorylation does improve direction independently of magnitude. Guidance-attributable recovery is 5.6-14.2%, not the 8-24% absolute. RESULT_guidance_is_an_amplifier.md |
| **Full displacement-vector error vs a zero-motion baseline** | **REFUTES the 7cir claim; guidance is off-axis** | Exact (identity verified to 1e-16). 7ciq/7cir guided RMSE 2.293/2.352/2.626 A vs 1.843 for predicting NO MOTION -- worse at every seed, guided and unguided. Confirms Saif's Jensen bounds (2.315, 2.590). Guidance buys ~0.19 A parallel and pays ~1.67 A orthogonal; the published statistic saw only the parallel part. Controls ~double their error. Only 4nnx (TRAIN) clearly beats zero-motion; 7dyn beats it marginally and guidance makes it worse at 2 of 3 seeds. Error is bias-dominated, so more samples cannot fix it. RESULT_displacement_vector_error.md |
| **Amplification factor vs its algebraic expectation** | **DEFLATED: no emergent effect** | w=2 implies 3(D_B-D_A) by algebra. Measured 2.26-3.02x with CIs all containing 3; only 4nnx differs (1.39-1.50x, attenuated). The earlier "amplifier" framing is corrected. |
| **Oracle interpolation + rigid/internal split** | **DECISIVE: error is directional; stop tuning** | cos(guidance step, needed correction) on the ensemble mean: 7cir **0.005/-0.036/-0.169** (0-3% addressable by ANY rescaling), 7dyn 0.32-0.43, 4nnx 0.42-0.51, controls **-0.69 to -0.83** (anti-aligned). Oracle a* on 7cir's ensemble mean is ~0 with 0.0-1.4% reduction. Guidance makes 7cir's motion 44-63% rigid against a 24%-rigid crystal target; 4nnx stays 23% against 32%. SURVIVING POSITIVE: ensemble-mean displacement improves at EVERY seed for 7dyn (0.104/0.184/0.172 A) and 4nnx (0.084/0.117/0.053 A), and 7dyn's a* > 1 means it UNDERSHOOTS there. RESULT_oracle_interpolation_and_rigid_split.md |
| **Audit of the scoring and checking code** | **RETRACTS two published claims** | 3 of 4 "independent" backbone-geometry flags are set by the plane template (omega 180.0 deg, CA-CA 3.804 A, both angles in band; N-CA-C is a pinned 1-3 pair) -- only the clash rate was independent, and the one genuinely independent check (chi1 torsions) is the one that FAILS. Specificity >= 2.0 is passed better by doing nothing (3.26 unguided vs 2.90 at w=2, monotonically decreasing), so that control cannot fire. w=0 bit-identity holds only for UNPROJECTED arms, not the headline ones. check_backbone_geometry.py reported perfect zeros and exit 0 for a non-existent arm -- reproduced, now fails closed. RETRACTION_geometry_and_specificity_evidence.md |
| **Is the unmodified prediction the right origin?** | **NO for 2 pairs -- and it is most of the error** | delta = d_xtal + (e_B - e_A), so the reference's error enters with a minus sign. The matched-noise bet that they cancel pays ONLY on controls (cos +0.80 to +0.89); on responsive pairs the errors ANTI-correlate (-0.30 to -0.48) and add. The ratio \|e_B-e_A\|/\|d_xtal\| orders every pair monotonically against cos(delta, d_xtal): 4nnx 0.51->0.92, 7dyn 0.91->0.51-0.64, 7cir 0.97-1.02->0.09-0.25, controls 1.34-1.53->negative. Crystal A as origin lifts 7dyn per-sample cos 0.22-0.36 -> 0.875-0.888 but does NOT help 7cir, whose e_B is 2.07-2.12 A -- 7cir is TARGET-limited, not reference-limited. Ensemble-mean reference is worse everywhere, which is the first direct evidence that per-sample noise matching helps. Translation is already removed by remove_mean; the contamination is conformational (87% of e_A's squared error). RESULT_the_reference_is_the_problem_for_some_pairs.md |
| **Does a crystal-A reference improve B-STATE ACCURACY?** | **NO -- cos 0.89 did not transfer** | Oracle ceiling from crystal A vs from D_A: 7dyn 0.743/0.785/0.610 vs 0.741/0.748/0.668 (gain -0.04 to +0.06 A, noise). The direction was right but a* is only 0.18-0.21 because D_B is already 0.70-0.87 A from crystal B -- nothing left to travel. Control rows are degenerate (a*~-1 returns crystal A, which for a control IS the answer). Crystal-A guidance arm NOT launched. |
| **Cross-error matrix + differential ratio** | **The design basis for a fine-tune** | SIGN CORRECTED: the reverse correction moves D_A THROUGH and PAST D_B (a*=-2.07, P(-1)==R verified), not away. For 7ciq/7cir, D_B is closer to BOTH crystals than D_A -- 7ciq's own prediction is the bad one (1.62 vs 1.26 on its own crystal), confirming the unmodified state needs correcting for that pairing. \|D_A-D_B\|/\|xa-xb\| = 0.13-0.16 (7dyn), 0.27-0.32 (7cir), 0.56-0.59 (4nnx), 0.80-0.96 (controls): the model produces the full differential where the truth is ~0 and a seventh of it where the truth is 2.3 A. RESULT_the_model_underproduces_the_differential.md |
| **Is the printed se 4-6x too small?** | **NO -- measured 0.6-1.3x; my own claim was wrong** | Blocker 11's note said the between-seed spread is 4-6x the quoted se, and I wrote that into the scorer's legend before computing it. Measured over 3 seeds on both metrics (scripts/analysis/between_seed.py): between-seed SE / within-arm se = 0.6 (7cir), 0.7 (7dyn), 1.3 (4nnx), identical on proj and recovered as it must be. 7cir's between-seed SD is 0.097 on a mean proj of 0.264 (37% relative) against a printed se of 0.090 -- right magnitude, wrong quantity. The inferential-unit objection stands; the 4-6x figure does not. Legend corrected. |
| **Does guidance replicate across 4 fresh seeds?** | **On recovery yes-ish; on the PRIMARY endpoint no** | Job 3678731, 4 seeds, config frozen. Full-vector displacement RMSE vs the zero-motion baseline: 7ciq/7cir is WORSE than predicting no motion at 4/4 seeds both guided (2.323-2.500) and unguided (1.897-1.978) against 1.843; 7ciq/7dyn beats zero but w=2 differs from w=0 by +0.022/+0.014/+0.012/-0.006 A, mean +0.011. Parallel error falls ~0.24 A while orthogonal rises ~1.70 A, and `proj` cannot see the orthogonal part. Recovery metric alone would have said 7dyn 4/4 and 7cir 3/4. CONTRAST GUIDANCE IS FINISHED. RESULT_four_seed_sweep_primary_endpoint.md |
| **Is the differential representable at all?** | **YES at low noise, NO at high noise** | Fixed-sigma ladder, 4nny/4nnx, pretrained weights (job 3679318). Differential ratio falls monotonically 0.973 (sigma 0.5) -> 0.365 (sigma 64); cos +0.991 -> +0.566. The sampled ensemble's 0.56-0.59 IS the sigma 16-32 behaviour, not an averaging artefact. So the model is not missing the representation -- the differential is unrecoverable from the noise levels that decide global layout. Any fix must act at sigma >= 8. Also: the PHOSPHORYLATED state is predicted better than the unmodified one at every rung above 8, matching the 7ciq/7cir cross-error result. RESULT_the_differential_is_lost_at_high_noise.md |
| **Does sigma-WINDOWED guidance survive the primary endpoint?** | **No -- refuted on existing dumps** | The ladder result predicted high-sigma-only guidance should help. Re-scored ctwin_w2/w4/w8 on displacement RMSE: on 7ciq/7dyn the UNGUIDED arm is best (2.236) and every window is worse (2.270-2.292); on 7ciq/7cir all lose to zero-motion and the windows (1.962-1.966) are worse than unguided (1.913); w=8 loses to zero-motion on both. Windowing only LIMITS harm (2.293 -> 1.962 on 7cir), never creates benefit. Cost: two minutes on dumps already on disk, no new run. RESULT_sigma_windowed_guidance_rejudged.md |
| **Do the projection arms beat the unguided baseline on displacement?** | **Only by breaking the molecule** | On 7ciq/7dyn the displacement ranking is the near-inverse of the chemistry ranking: best disp bp_p2plc 2.074 A is 21/100 intact with a DETACHED phosphate (OG-P 2.66-5.x A vs ~1.6); bp_p2rc 2.105 A is 3/100 intact with a C-N bond of 0.701 A; the only arm with usable chemistry is unguided bp_r0 at 98/100, which has the WORST displacement (2.236). Breaking bonds buys freedom to travel toward the target. RULE: a displacement score is meaningless without the chemistry of the same dumps beside it. RESULT_displacement_is_bought_with_chemistry.md |
| **Is the `diff` gain specific to the true target?** | **NOT ESTABLISHED -- step size uncontrolled** | `sham` (permuted target) degrades disp_err by +0.91 A at sigma>=4 where `diff` improves it by -0.21 A, but `sham`'s gradient norm is a median 2.07x `diff`'s (4.43 vs 1.73) and clips at 10.0 on 2/15 steps where `diff` clips on 1. Overshoot along a correct direction degrades an endpoint too, so the sign does not separate target content from step magnitude. Per-step |g| matching cannot fix it: the endpoint is cumulative. Needs a scaled-sham arm with matched gradient norms. RESULT_paired_ft_vs_diff_training_trace.md |
| **Does ANY training-free arm beat the unguided model at matched chemistry?** | **No -- 40 arms, none** | Joint sweep of every arm with 7ciq/7dyn dumps on displacement RMSE + chemical validity. No arm beats zero-motion on 7ciq/7cir (best bp_p0cn 1.906 vs 1.843). On 7ciq/7dyn every chemistry-passing arm beats it by 0.03-0.19 A, all inside the measured four-seed range (w0 2.143-2.228, w2 2.121-2.234), so none is an effect. Validity splits cleanly: unguided/light projection 93-99% intact, whole amplification family 1-16%. The displacement leaders (p2plc 2.074, p2rc 2.105) are 21/100 and 3/100 intact. RESULT_joint_endpoint_sweep_all_arms.md |
| **Two-stage state transfer** (predict A, re-noise, denoise as B) | **PROPOSED then DOWNGRADED before running** | Mechanism needs A's error to persist into B so it cancels in the differential. The existing re-noise scan (basin_f0.0/0.5/0.7, start sigma 2560/54.6/5.2) returns pepCA 0.976/1.102/0.930, all agreeing within SE: the model erases its starting point and returns its one answer per sequence. So nothing persists and nothing cancels. NOT refuted -- the scan re-denoises with the SAME conditioning and has no point at sigma 1-2 (f0.9, sigma 0.128, is a CORRUPT file; f0.3 has no coords.npz) -- but the prior is now against it. PROPOSAL_two_stage_state_transfer.md |

## Added 2026-12-27 — Phase 2: generalizable recovery mechanism (Saif's redirect)

Saif's instruction, verbatim intent: stop treating this as "replicate Ernest's protocol."
Take scientific ownership. Core question now: **does Boltz internally encode the correct
phospho-conditioned conformation, and can we recover it at inference, in a way that
generalizes** (not just on 4nny/4nnx, which is IN TRAINING)? Secondary: audit standing
confounds (noised crystal coords, skip connections) in the trunk-patching result chain;
read adjacent literature; use crystal structures for mechanistic feature engineering;
consider non-pMHC data (Zenodo 14217158, "phosphocontrol", Correa Marrero et al., matched
phospho/non-phospho structure pairs across many proteins, CC-BY-4.0, bioRxiv
10.1101/2024.10.18.617420) if pMHC data scarcity limits generalization claims.

**Compute constraint, stated plainly:** allocation MCB26003 expires **2027-01-08 — 12 days
from today**, no rollover. LS6 runs one job at a time regardless of queue depth. This caps
what can be tested empirically; prioritize ruthlessly over breadth.

**Four threads opened, dispatched to independent agents before any new GPU spend:**
1. Confound audit — does `s_trunk`/`z_trunk` computation, or the splice/patch replay
   (`scripts/splice_trunk_parts.py`, `splice_trunk_diffusion.py`,
   `scripts/analysis/patch_trunk_to_diffusion.py`), ever route noised/true coordinates of
   the record being patched INTO, or of the donor, through a path other than the declared
   tensor (recycling, templates, atom-encoder skip connections into the diffusion module)?
   If so, "the trunk route is sufficient" (RESULT_trunk_patching_produces_the_differential.md)
   may be partly coordinate leakage, not learned encoding. Also reconciles an apparent
   contradiction: this ledger's own Model-Internals table calls "no SEP/TPO/PTR token,
   res_type UNK" the "root cause" (2026-12-13-era), while mhc-boltz-project memory
   (2026-12-15) establishes phosphorylation RE-TOKENISES at the atom level (9->18 tokens)
   and res_type is a coarse channel that doesn't preclude richer atom-level signal reaching
   the trunk. Likely the Model-Internals table is SUPERSEDED, not contradicted — confirm
   and mark it.
2. Generalization test of trunk-patching recovery (RESULT_trunk_patching_produces_the_differential.md
   was run on 4nny/4nnx ONLY, a training pair) on genuinely held-out pairs: 7ciq/7cir,
   3fqt/3fqu. Gated on thread 1's findings.
3. Independent audit of never-run, GPU-affecting code sitting uncommitted in the working
   tree: `src/clash_guidance.py`, `patches/clash_guidance_patch.py`,
   `tests/test_clash_guidance.py` (the classifier-style P6-clash-clearance guidance pilot,
   fully pre-registered in PLAN_clash_guidance_pilot.md, <1hr A100 estimate, built-in P4
   negative control) — per standing audit-before-submission. Also sweeps in the
   already-made but uncommitted `openmm_interface_score.py`/`openmm_energy_scan.py`/
   `openmm_minimize.py` edits from the matched-seed-RNG work.
4. Literature + Zenodo/phosphocontrol dataset scoping: usable non-pMHC held-out pairs,
   train-cutoff status, and adjacent methods for diffusion-guidance/internal-representation
   steering toward alternate conformational states (precedent: ConforMix, AF-cluster/
   SPEACH_AF-style perturbation methods) — feeds "develop novel algorithms."

No new LS6 job submitted yet pending threads 1 and 3. [[goal-north-star]]

## Added 2026-12-27, continued — held-out generalization test submitted

Before touching LS6, checked clone sync (standing rule): found one unpushed
LS6-local commit (reconciled, see above) and verified the two openmm scorer
files and the matched-seed interface scorer were already byte-identical
between clones -- no regression, false alarm caught before acting on it.
Reset LS6 to origin/master after capturing the one real difference.

Also found a pre-existing, unfinished clash-guidance sandbox on LS6
(`boltz-src-clashguid/`, `clashguid_build/` symlink farm, dated 2026-12-22)
with the clash-guidance patch applied but NOT yet wired to any SLURM driver
and NOT carrying today's keyed-noise fix. Applied the same fix directly to
that sandbox's `diffusion.py` and regenerated
`patches/boltz-src-with-clashguid.expected.diff`. The `scripts/ls6_unfrozen.slurm`
elif-chain still has no entry for clashguid (never wired) -- the pilot needs
a dedicated driver script, not yet built. Also noted: `forcefields/phosaa10.xml`
now exists on LS6 (untracked) -- investigated and resolved below (section 6): it is a
DEAD, abandoned leftover (dated 2026-12-21, one day before the working fix), superseded by
`forcefields/phosaa14SB.xml`, which IS tracked, committed and in active use. No script
references `phosaa10.xml`; grepping every `.py`/`.slurm` file for it returns nothing. Left
untracked on LS6 and not committed -- it isn't needed and committing a dead file invites
someone to wire it up later by mistake.

**Submitted jobs 3718370 (7ciq:7cir) and 3718371 (3fqt:3fqu)** via
`scripts/ls6_patch.slurm`, reusing the exact machinery that produced the
original 4nny/4nnx trunk-patching result (`patch_trunk_to_diffusion.py` +
`patch_recovery.py`), now with the pocket_feature guard from the confound
audit. `--tensors s_trunk` only (skip the trivially-null s_inputs and the
secondary z_trunk to control cost on two new pairs); `--samples 20`;
`--truth-arm pb_off` (verified to hold intact structures/coords.npz for all
four records: 7ciq, 7cir, 3fqt, 3fqu); separate `--out` roots
(`runs/eval_val99_heldout_ciqcir`, `_3fqtu`) because condition directory
names (`patch_real_s_trunk_n8/...`) are NOT pair-qualified and would have
collided with the original 4nny/4nnx result if run into the same root --
caught by reading the script before submitting, not after. This is the
central generalization test: does the trunk-patching recovery (34% on a
TRAINING pair) replicate on pairs Boltz-1 never trained on?

## Added 2026-12-27, continued -- generalization result, and a labeling error caught before it was reported

**Correction first.** The job that ran as pair `3fqt:3fqu` was set up and described
(including in this ledger's own previous entry) as a second held-out
generalization test alongside `7ciq:7cir`. That is wrong. Checked directly against
`scripts/score_state_contrast.py`'s own `RELEASED` table (not against memory):
`3fqt`/`3fqu` released 2009-03-03, `4nny`/`4nnx` released 2014-11-19 -- both well
before the 2021-09-30 Boltz-1 training cutoff. `3fqt:3fqu` is a TRAINING pair, the
same status as `4nny:4nnx`. Only `7ciq`/`7cir` (released 2022-03-09) is genuinely
post-cutoff. The confusion came from this project's OTHER sense of "held-out" (held
out of checkpoint/validation selection, used earlier for fine-tuning-transfer work)
-- a different thing from "held out of pretraining," and conflating the two is
exactly the leakage trap `seen_in_training()`'s own docstring warns about. Caught by
reading the table directly before writing anything to Saif, not after.

**The actual held-out test: 7ciq/7cir (post-cutoff, jobs 3718370 + 3718400).**
Scoring hit a second, smaller mistake first: `--out` was set to a pair-specific root
(`runs/eval_val99_heldout_ciqcir`) to avoid the condition-name collision noted
above, but `patch_recovery.py --root` resolves BOTH the prediction dumps AND the
`--truth-arm` path under the same root (`frame_and_truth`/`preds_in_frame` both do
`os.path.join(root, arm)`), so the truth arm `pb_off` (which lives under the
original `runs/eval_val99/`) wasn't found there. Fixed by symlinking
`runs/eval_val99/pb_off` into the new root rather than moving anything -- cheap,
reversible, no GPU time lost (the expensive sampling stage had already completed
and dumped `coords.npz` for every condition; only the final CPU-only scoring step
had failed).

Real recovery on 7ciq/7cir, dose n8/n9 (full dose), s_trunk only, n_random=1 (job
3718370):

| arm | recovery | cos | shift (A) |
|---|---|---|---|
| real_s_trunk_n8 | +0.0915 [+0.0795,+0.1050] | +0.613 | 0.946 |
| real_s_trunk_n9 (all) | +0.0908 [+0.0789,+0.1038] | +0.618 | 0.931 |
| rand0_s_trunk_n8 | +0.0198 | +0.339 | 0.330 |
| rand0_s_trunk_n9 | -0.0149 | -0.346 | 0.221 |

10 shared peptide positions, |true differential| = 5.8282 A.

Read cos first, per `patch_recovery.py`'s own guidance, not recovery (recovery
conflates direction with magnitude). The real patch's cos is positive and stable
(+0.613, +0.618) across both doses; the single random draw's cos is smaller and
actually FLIPS SIGN between n8 and n9 (+0.339 -> -0.346), consistent with it being
noise rather than a specific direction -- but n_random=1 is exactly the weak-control
case `RESULT_trunk_patching_produces_the_differential.md` itself warned about
("a single draw cannot tell 'the real direction is special' apart from draw-to-draw
variance"). A second job (3718400, same pair, same truth arm, n_random=8, tensors
s_trunk only, `--out runs/eval_val99_heldout_ciqcir_nrand8`) was submitted
immediately to firm up the specificity claim with multiple random draws before this
number is treated as settled.

**Reading so far, to be revised once 3718400 lands:** the trunk-patching mechanism
shows a real, directionally-correct, but much WEAKER signal on a genuinely
post-cutoff pair than on the training pair it was discovered on (cos +0.61 vs
+0.757; recovery ~9% vs ~34%). This is evidence the model's internal
phosphorylation-response representation carries SOME information that generalizes
beyond memorizing 4nny/4nnx specifically -- not nothing, not the full training-pair
effect. The 3fqt/3fqu number (recovery +0.2021, cos +0.455 at n8, job 3718370 /
`runs/eval_val99_heldout_3fqtu`) is a second TRAINING-pair replicate of the original
4nny/4nnx finding, not a generalization data point -- useful as a robustness check
(the mechanism isn't a 4nny/4nnx-specific fluke) but must not be pooled with 7ciq/7cir.

## Added 2026-12-27, continued -- 8-random-draw specificity check on 7ciq/7cir (job 3718400)

Scored against 8 independent random-direction draws (`rand0`..`rand7`, each matched in
representation-space norm, per the existing convention), not the single draw job 3718370 used.

Average cos across the two meaningful doses (n8, n9 -- the two that actually span the
phosphosite; n1/n2/n4 are all near-zero shift and uninformative) for each of the 9 draws:

| draw | avg cos (n8,n9) |
|---|---|
| **real** | **+0.616** |
| rand7 | +0.217 |
| rand2 | +0.180 |
| rand6 | +0.145 |
| rand4 | +0.105 |
| rand5 | +0.020 |
| rand0 | +0.016 |
| rand1 | -0.118 |
| rand3 | -0.252 |

Real ranks #1 of 9 at BOTH n8 and n9 independently, on BOTH cos and rec/A (4 independent
rank-1 finishes, though n8/n9 and cos/rec/A are correlated with each other, not 4 independent
trials -- the honest single number is the combined-dose rank). Real is also the most STABLE
across dose (0.613 -> 0.618, n8->n9) while every random draw swings by 0.3-1.2 cos units
between the same two doses (e.g. rand1: -0.691 -> +0.455) -- consistent with a real, low-
dimensional direction vs. 8 independent noise draws, though this is a qualitative observation,
not a statistical test on its own.

**Exact permutation read (the number that matters): real is the single most extreme of 9
exchangeable draws under the null that it's no different from a random direction -- one-tailed
p = 1/9 ~= 0.111.** Not significant at a conventional 0.05 threshold with only 8 random draws.
Real, directionally consistent, ranks top of the set -- but "weak-to-moderate suggestive
evidence", not a clean positive, is the honest characterization at this n.

Submitted job 3718418 (same pair/config, `PATCH_NRANDOM=19`, `--out
runs/eval_val99_heldout_ciqcir_nrand19`) to match the null-direction count published steering
work uses for exactly this reason (noted in `RESULT_trunk_patching_produces_the_differential.md`).
At n_random=19, real ranking #1 of 20 gives p=0.05 by the same exact test -- the smallest
random-draw count that can clear the conventional bar on this design. This is the number to
quote as the generalization headline, not the n=1 or n=8 passes above, which stay in the
ledger as the audit trail.

## Added 2026-12-27, continued -- the decisive number: 7ciq/7cir generalization, n_random=19 (job 3718418)

**This is the headline result for the whole Phase-2 redirect: does the trunk-patching
sufficiency effect (34% recovery, cos +0.757 on the TRAINING pair 4nny/4nnx) survive on a
pair Boltz-1 never saw in pretraining?**

Scored against 19 independent random-direction draws, matching the null-direction count
published steering work uses (see job 3718400's entry above for why). Combined-dose metric
(average cos across n8 and n9, the two doses that actually span the phosphosite -- n1/n2/n4
are near-zero shift and uninformative either way):

**Real ranks #1 of 20 draws (1 real + 19 random). Exact permutation one-tailed p = 1/20 =
0.05 -- exactly at the conventional significance threshold, not comfortably below it.**
Real's value (+0.616) clears the next-highest random draw (rand4, +0.497) by a real margin
(0.12), not a photo finish for the TOP spot -- but 0.05 itself is the threshold, not a
cushion, and this is computed from one record pair, so it is the floor of confidence, not a
settled conclusion.

A closer look at the two doses separately is informative about WHY this is borderline rather
than clean: at n8 alone, real (+0.613) is still rank 1 of 20, by a much tighter margin
(next-highest random, rand15, is +0.592). At n9 alone, real (+0.618) is rank 3 of 20 -- two
random draws exceed it (rand12 +0.703, rand4 +0.688). But both of those draws are wildly
UNSTABLE across dose: rand12 swings from -0.615 at n8 to +0.703 at n9 (a 1.32 flip), rand4
from +0.306 to +0.688. Real is stable (+0.613 -> +0.618, a 0.005 difference) -- no single
random draw matches real's combination of high cos AND stability across dose. This is the
qualitative signature of a real, low-dimensional causal direction vs. 19 independent noise
draws, and it is why the combined/average metric (which rewards consistency, not a lucky
single dose) is the right one to quote, not a cherry-picked single-dose number in either
direction.

**Reading, stated at the honesty level the data supports:** the trunk-patching mechanism's
causal effect is NOT a training-pair memorization artifact -- it shows a real, specific,
directionally correct signal on 7ciq/7cir (released 2022-03-09, two and a half years after
the 2021-09-30 pretraining cutoff), borderline-significant at the conventional threshold with
19 null draws, and clearly weaker than on the pair it was discovered on: cos +0.62 vs +0.757
(82% of the training-pair alignment), recovery +9.1% vs +33.6% (27% of the training-pair
magnitude). The trunk genuinely carries SOME of the phosphorylation-response information in a
way that is not specific to 4nny/4nnx -- but most of the training-pair's effect size does not
transfer, and p=0.05 on n=1 held-out pair is a floor, not a ceiling, on confidence. This
result generalizes the MECHANISM (the trunk route suffices for part of the effect), not the
full EFFECT SIZE.

**What would make this stronger, not yet done:** a second genuinely post-cutoff pair (the
Zhao-family 7s7e/7s7f or 7rzd/7rzj, both released 2022-11-02, also post-cutoff per
`RELEASED`) scored the same way, to see whether 7ciq/7cir's borderline result replicates or
was itself a lucky draw on one pair.

## Added 2026-12-27, continued -- 7s7e/7s7f was the wrong second pair; caught before overclaiming

Ran job 3718504 (7s7e:7s7f, post-cutoff, same 19-random-draw design as the 7ciq/7cir test)
expecting a straightforward replication check. Got a sign-flipping, unstable result (real
cos +0.307 at n4, -0.131 at n8 -- unstable across dose, the exact signature I used ABOVE to
argue random draws, not real ones, look like noise). Before writing that up as "replication
failed, maybe 7ciq/7cir was a fluke," checked `|true differential|` for this pair the same way
job 3718418's score printed it: **0.4277 A total / 9 positions, rms 0.1426 A/atom.** This
project's own established same-state crystal-reproducibility noise floor (section 7 above) is
**0.287-0.870 A** Ca RMS between two deposits of the IDENTICAL state. 7s7e/7s7f's own
phospho-induced differential is BELOW that floor -- this pair's two crystals barely differ at
all, so there is effectively nothing for any method, real or random, to recover. A sign-flip on
a near-zero target vector is not informative in either direction; this is the same shape of
mistake as "a null is a failure to reject, never an equivalence" (section 2 of
[[run-hygiene-rules]]) -- scoring the recovery is fine, but publishing it as bearing on the
generalization question would not have been.

**Checked every other post-cutoff candidate's differential BEFORE spending more GPU** (cheap,
CPU-only, reusing the existing `pb_off` truth dumps, no sampling needed):

| pair | released | shared pos | \|differential\| | rms/atom | verdict |
|---|---|---|---|---|---|
| 7ciq/7cir | 2022-03-09 | 10 | 5.828 A | 1.843 A | well-powered (already tested, p=0.05) |
| 7ciq/7dyn | 2022-03-09 | 10 | 7.316 A | 2.314 A | well-powered -- next test |
| 7cir/7dyn | 2022-03-09 | 10 | 8.013 A | 2.534 A | well-powered, same family as above |
| 7s8a/7s8f | 2022-11-02 | 9 | 0.871 A | 0.290 A | borderline, right at the noise floor's edge |
| 7s7e/7s7f | 2022-11-02 | 9 | 0.428 A | 0.143 A | **below the noise floor -- uninformative** |
| 7rzd/7rzj | 2022-11-02 | 9 | 0.251 A | 0.084 A | **below the noise floor -- uninformative** |

Submitted 7ciq:7dyn (job tracked below) as the next real test. Note it shares 7ciq with the
already-tested pair, so it is NOT a fully independent biological system -- it tests a
DIFFERENT chemical transition (unphosphorylated -> doubly-phosphorylated, vs. 7cir's singly-
phosphorylated) on the same peptide/allele, which is still a genuine, informative check (the
trunk-patching machinery has never been run on a double-phospho target), just not as strong a
generalization claim as a second, unrelated peptide/allele would be.

## Added 2026-12-27, continued -- 7ciq/7dyn: a clean null, and it does NOT retract the 7ciq/7cir finding

Job 3718533, same design (19 random draws, s_trunk, truth-arm pb_off). Only dose available is
n8 (this pair's shared patchable range tops out there, not n9 -- a property of the donor,
not a bug). |true differential| = 7.316 A (rms 2.314 A/atom, the largest tested, 25% bigger
than 7ciq/7cir's).

**Real cos = +0.448, rank 10 of 20 draws, exact permutation p = 0.50 -- dead center of the
random distribution (random mean 0.217, median 0.442).** No signal at all: real is
statistically indistinguishable from a random direction on this transition.

**This is a clean, informative null, not a retraction of the 7ciq/7cir result (p=0.05, rank
1/20) above -- they test DIFFERENT chemistry.** 7ciq:7cir is unphosphorylated ->
SINGLY-phosphorylated; 7ciq:7dyn is unphosphorylated -> DOUBLY-phosphorylated. The
trunk-patching mechanism (splice one donor's s_trunk into a host, from a single captured
state) shows weak-but-real, above-random signal for the single-phosphorylation transition on
a held-out pair, and NO signal for the double-phosphorylation transition on the same
peptide/allele system. Plausible reading: a one-shot linear splice of a single donor's trunk
state captures only so much of a conformational change, and the double-phospho transition
(2.3 A/atom, the largest differential in the whole project) may simply be too large a jump for
this particular intervention, independent of whether the TRUNK representation itself encodes
the double-phospho response (a representational-sufficiency question this null cannot answer,
since a null here is also consistent with "the trunk encodes it but a single-tensor splice
can't extract it").

**Updated headline for the whole Phase-2 generalization question:** the trunk-patching
mechanism's causal sufficiency generalizes, borderline-significantly, to a held-out
SINGLY-phosphorylated pair (7ciq/7cir, p=0.05) and NOT to a held-out DOUBLY-phosphorylated
pair on the same system (7ciq/7dyn, p=0.50). The claim that should go to Saif/Ernest is
scoped to single-site phosphorylation, not phosphorylation in general -- and the
double-phospho null is itself a finding worth a slide (it says something about the LIMITS of
what a single-tensor trunk splice can do, a question Ernest's redirect explicitly asked us to
separate: conditioning vs. sampling vs. confidence-ranking failures).

Not pursuing 7cir:7dyn (same donor, same double-phospho transition, lower marginal value than
diversifying to the other open threads now) unless Saif wants the extra confirmation.

## Added 2026-12-27, continued -- independent audit of clash_guidance.py and state_restraint.py, before either touches GPU

Closes thread 3 from this Phase's kickoff list (line 163 above), queued since the redirect
and never separately written up. Also covers `state_restraint.py`'s new feats-wiring
(`peptide_residue_atoms_from_feats`, `p4_p5_restraint_atoms_from_feats`,
`p4_p7_restraint_atoms_from_feats`, committed `a79ca63`), finished today, before building its
sampler patch -- the standing audit-before-submission rule, applied at the actual GPU boundary
rather than at every commit.

**`state_restraint.py`: no defects found.** The auditor deliberately replayed every attack
that worked against its sibling (below) and it either passed clean or doesn't apply by
construction (it restrains two NAMED atoms, not a pooled soft-min over a large "other" set, so
the contamination bug below structurally can't occur here). Independently re-derived all four
crystallographic targets (P4-P5: 5.308 A SER / 3.321 A SEP; P4-P7 Cα-Cα: 9.334 A / 7.729 A)
straight from `data/7ciq.cif`/`data/7cir.cif` with gemmi and matched to 3 decimals --
confirms the numbers the restraint math and PLAN doc are built on, independently of the
session that first measured them. **Verdict: clear to build the GPU-facing sampler patch.**
One preventive (not bug-driven) test added: finite gradient at exact query/anchor coincidence.

**`clash_guidance.py`: 3 real defects, all fixed, none had touched GPU.** Confirmed via
`scripts/ls6_unfrozen.slurm` (still no clashguid branch) that nothing reported to date used
this code, so nothing is retracted -- this is the audit-before-submission rule doing exactly
what it's for.
1. `clash_atoms_from_feats`'s "other" pool excluded only the 4 phosphate-named atoms, not the
   rest of the phosphorylated residue -- leaving the covalent P-OG bond (~1.6 A) inside
   "other", unlike `combined_cluster_clash.py`'s own definition (excludes the whole residue).
   Measured directly on `data/7cir.cif`: that bond supplied ~75% of `soft_clearance`'s
   soft-min weight at tau=0.5, not a real clash. Fixed: "other" now excludes the whole residue.
2. The missing-atom check only accepted O1P/O2P/O3P, not the OP1/OP2/OP3 variant
   `PHOSPHATE_ATOMS` already detects -- a false-positive refusal on valid data (dormant: all
   11 local CIFs use the O1P convention, but every other naming-sensitive spot in this project
   handles both). Fixed with the same try-both approach `state_restraint.py` already used.
3. `soft_clearance`'s manual `(diff**2).sum(-1)**0.5` gives a 0/0 gradient if a query and an
   "other" atom land at exactly the same coordinates (padding at the origin; unresolved
   density). `state_restraint.py`'s sibling function already avoided this by using `.norm()`
   instead -- accidentally, not by design in either docstring. Fixed with a <1e-6 A epsilon.

8 new properties + 4 new mutants (clash_guidance) and 1 new preventive property
(state_restraint) committed alongside the fixes (`9d3496c`); both suites fully pass. Also
confirmed: the inference_mode(False)/enable_grad() pattern (this project's two-time-bitten
landmine) is correctly implemented in both modules; chain-scoping and rank-by-sorted-
residue_index are correct in both, including under gapped/offset numbering;
`clash_guidance_patch.py`'s anchor pre-checks fail loudly rather than silently no-op-ing (could
not be verified against the real, gitignored `diffusion.py` -- that remains the one thing no
local audit can close, same blocker as the still-open clash-guidance x_T check).

**Next:** build the sampler patch + SLURM driver for `state_restraint.py` (the P4-P5/P4-P7
2x2 pilot, PLAN_state_defining_distance_restraint.md's arms A/B/C/D). `clash_guidance.py`'s own
pilot (PLAN_clash_guidance_pilot.md) is now also audit-clean and still has no SLURM driver --
unblocked but not the current priority.

**Added 2026-12-27, continued -- the sampler patch, a real smoke test, and the bug only a
real smoke test could have caught.** Built `patches/state_restraint_patch.py`, mirroring
`clash_guidance_patch.py`'s structure exactly (`12d55e0`). Verified locally against a synthetic
stand-in `diffusion.py` built from the sibling patch's own anchor text: all 4 anchors matched,
output parsed as valid Python, and a runtime test using the real `state_restraint.py` showed
the nudge moving a distance from 9.513 A toward a 3.321 A target, composing cleanly with both
restraints on, and refusing loudly on both missing preconditions. This was as far as local
verification could go -- the real `diffusion.py` is gitignored, LS6-only, the exact gap the
previous entry named.

Applied the patch to LS6's real checkout (confirmed clean `carry` base first): all 4 anchors
matched on the first try. Declared it the 10th boltz-src patch state. Built a deliberately small
smoke test (`scripts/ls6_staterestraint_smoke.slurm`, n=3/arm, 4 arms matching the plan's 2x2
design) specifically to answer two questions the synthetic stand-in could not: does the patch
fire correctly against the real sampler, and is `BOLTZ_RESTRAINT_PEP_ASYM=2` actually right for
this scaffold. Submitted as job 3718881.

It failed, and it failed usefully. Every arm's own `[staterestraint]` report printed "nudged 0
steps," and the post-run diagnostic -- which parses the achieved P4-P5/P4-P7 distances straight
out of the output PDBs -- showed arms A and B bit-identical, and arms C and D bit-identical.
A and B share input chemistry and differ ONLY in restraint target; so do C and D. Bit-identical
results on the one comparison the test existed to make meant the restraint never touched the
coordinates, in any arm, despite its own setup banners correctly reporting the right atoms (SER/
OG for the unphosphorylated arms, SEP/O3P for the phosphorylated ones) and the right target and
weight.

Root cause, confirmed by reading the real patched file on LS6 directly rather than guessing:
the per-step nudge had been spliced one block too deep. `_vb = _bpm.violations(...)` -- the
anchor both this patch and `clash_guidance_patch.py` use to guarantee the nudge lands before
bond projection's cleanup -- sits INSIDE bond projection's own gate, `if _bp is not None and
float(t_hat) <= _bp["cfg"]["sigma_max"]:`. `_bp` is `None` unless bond projection's own env var
is separately set, which this smoke test (correctly, per the plan) never set. So the whole
nested block, nudge included, never ran -- not because of anything wrong with the restraint
math or the atom indices, but because the splice had quietly made it a dependent of a feature
it has no reason to depend on. `clash_guidance_patch.py` has the byte-identical bug, unnoticed
by the independent audit two sections up, which (correctly, by its own scope) reviewed the pure
math module and never ran on real GPU to have a chance to hit this.

Fixed both patches the same way: anchor on bond projection's gate LINE itself, insert the
restraint/guidance check as an independent sibling immediately before it, so ordering is
preserved when bond projection IS on and the dependency is gone when it is not. Reverted LS6's
`boltz-src` to a verified-clean `carry` state (via `git apply` of its own captured
`boltz-src-with-carry.expected.diff`, confirmed byte-identical after), reapplied the fixed
patch, and this time confirmed the fix by READING the resulting file's actual control flow
directly -- not just trusting the patch script's "applied" printout or a synthetic stand-in,
since that is exactly what missed it the first time. Regenerated and recommitted the expected-
diff, resubmitted as job 3718947. Generalized into `run-hygiene-rules.md` principle 5: an
anchor matching once, and valid Python syntax, do not verify the splice landed in the right
SCOPE.

This is the second time in one day this project's own audit-before-GPU discipline worked exactly
as designed (first: the independent audit catching clash_guidance's 3 defects before GPU; now:
a deliberately cheap smoke test catching a defect no static audit or synthetic test could have
seen). Nothing reported to date used either patch, so nothing is retracted.

**Added 2026-12-28 -- the fixed smoke test's own result, and a one-finding detour that closed
cleanly.** Job 3718947 (the nesting fix applied) showed the restraint genuinely working: all
200 steps nudged in every arm, and the two mismatched-target arms land close to the OTHER
chemistry's target, not their own -- e.g. arm B (unphosphorylated input, restrained toward the
phosphorylated-state target) achieves P4-P5=3.830/P4-P7=7.609 A against a 3.321:7.729 A target,
nearly matching arm C's own-chemistry 3.453:7.749. The restraint can override what input
chemistry alone would produce, in both directions, on both distances.

But `check_chem_validity.py` found the sep4-input arms only 2/6 chemically intact (a stretched
C4-N5 backbone bond, 1.53-1.56 A against the valid 1.20-1.45 A), while the none-input arms were
6/6 clean. Per principle 6 of `run-hygiene-rules.md` ("before ANY structural claim, gate on
chemical validity"), this blocked calling the result clean until resolved. Ran a single cheap
restraint-OFF sep4 sample (job 3719222, same patched boltz-src, both `BOLTZ_RESTRAINT_*_TARGET`
env vars simply unset) as the isolating control: it showed the SAME stretch (1.543, 1.528 A) at
the same ~1/3 rate. The restraint is exonerated -- this is pre-existing to sep4 input, not
caused by the nudge.

Root cause, found by name rather than left as an unexplained confound: this project already
has `RESULT_bond_projection_fixes_the_gate_not_the_backbone.md`, which measured exactly this --
raw, unprojected phosphorylated inputs carry C-N bond violations, and "projection alone (p0cn,
w=0) is harmless... intact 96%". Neither smoke-test run, nor the control, had turned
`BOLTZ_BOND_PROJECT` on at all (`_bp` was `None` in all of them -- the same variable whose
gating bug this whole thread started by fixing, just now hit from the opposite side: not a
splice bug, just never armed). Added `BOLTZ_BOND_PROJECT=cn BOLTZ_BOND_SIGMA_MAX=30` to the
smoke test (matching every other script that turns this on), resubmitted as job 3719439. This
is a config omission in the smoke test, not a new defect in any patch; the restraint's own
nudge still runs before projection's cleanup on the same step, by construction, so turning
projection on should not fight it. Caveat carried forward from the older report's own ERRATA:
C-N passing does not mean every bond near the modified residue is sound (N-CA/CA-C/CA-CB can
still fail) -- "intact" here is the same two-bond definition `check_chem_validity.py` has
always used, not a stronger claim.

**Added 2026-12-28, continued -- job 3719439 (bond_projection on): clean on mechanism and
validity, genuinely mixed on the plan's decisive criterion.** `check_chem_validity.py` against
all 12 samples (after moving the stale CTRL_off control's own output out of the same directory
tree, which had inflated the first check to 7/9 by mixing today's run with a pre-existing-bug
sample): **12/12 intact, EXIT 0.** The restraint's own directional effect is essentially
unchanged from the pre-fix run (third-decimal differences only) -- bond_projection and the
restraint compose cleanly, as the patch's ordering was designed to ensure.

This plan's own pre-registered criterion 3 is the decisive one: arm B's (wrong chemistry,
forced target) shift must be SMALLER than arm C's (native chemistry, same target), or the
restraint is just overpowering the model's own geometry and "recovery" is the wrong word for
whatever the matched arm does. Checked both target directions precisely (residual =
|achieved-target|):

| target | native arm | native residual (P4P5/P4P7) | forced arm | forced residual (P4P5/P4P7) |
|---|---|---|---|---|
| SEP-native (3.321:7.729) | C | 0.131 / 0.022 | B | 0.510 / 0.120 |
| SER-native (5.308:9.334) | A | 0.255 / 0.457 | D | 0.025 / 0.229 |

For the SEP-native target, native chemistry (C) clearly beats forced (B) -- consistent with
criterion 3, the hoped-for result. For the SER-native target, **forced chemistry (D) beats
native (A)** -- the opposite asymmetry. This is not a result to explain away: at n=3/arm, either
reading could be sampling noise, and the smoke test was never powered to settle criterion 3 --
only to check that the mechanism fires and stays chemically valid, both of which it now does
cleanly. The honest reading is that criterion 3 is UNRESOLVED, not passed, and the mixed
direction is itself a reason to want real power before trusting either half. A plausible
mechanistic account for the asymmetry (SEP's O3P may simply give the restraint "cleaner"
leverage than SER's OG regardless of pull direction, a property of the atom, not of whether
the pull matches the input's own chemistry) is speculation, not registered, and not to be
reported as a finding.

**Decision: proceed to the full n=20/arm pilot rather than a weight sweep first.** A weight
sweep tunes a quantity criterion 3 hasn't even been shown to behave correctly under at any
weight; the pilot's own proper power is what resolves criterion 3, which is the actual
prerequisite, not a nice-to-have. w=0.25 carries forward unchanged, explicitly still untuned.
Next: build the pilot's own driver, resolving the open harness question (raw `boltz predict`
CLI vs. whatever `pool_classify.py` expects) before scaling sample count.

**Added 2026-12-28, continued -- `pool_classify.py` does not exist; built the real
classifier, and it surfaces a harder question than the harness one.** Checked directly:
grepped and `find`-ed both the Mac clone and all of LS6 for anything named `pool_classify.py`
-- nothing, anywhere. The plan's own reference to "pool_classify.py's method" named a METHOD,
not a script that was ever actually built under that name. The repo's real groove-frame
classification code (`score_phosbench.py`'s `Rec`, used by `score_state_contrast.py` and
`cross_error_matrix.py`) loads a per-record NPZ dump the custom eval harness produces
(`STRUCTURE_DUMP_IDS=all`), not the raw per-sample PDBs `boltz predict --output_format pdb`
writes -- which is what this pilot's own driver uses. Rather than route the pilot through that
harness, built `scripts/score_restraint_pilot.py`: a thin adapter over `structio.py`'s already
self-tested `pep_rmsd_framed` (GROOVE_180 frame, `mhc_chain="A"`/`pep_chain="C"` matching this
project's own scaffold convention exactly) -- no new superposition math, just locate PDBs,
read CAs, classify by which crystal truth (7CIQ vs 7CIR) each sample's peptide is closer to.
Self-tested against synthetic data with a deliberate reversed-argmin mutant that the test
correctly catches. Confirmed working on LS6 against real data (job 3719439's own 12 samples,
no new GPU time spent).

**That real run surfaced something more important than the harness question.** The restraint
clearly moves the two TARGETED distances (confirmed three times now). It does NOT visibly move
the overall conformational classification: arm C -- native SEP chemistry, restrained toward its
own native target, "the actual fix if it works" -- comes back **0/3 7CIR-like**, no different
from arms A and B (1/3 each) or arm D (0/3). At n=3/arm this is not a definitive null (if the
true rate for arm C were even 30%, 0/3 happens about a third of the time by chance alone), but
it is not nothing either: the one arm the plan most wants to move shows no visible movement on
the metric the plan actually cares about, only on the two scalar distances standing in for it.
This is the same lesson `score_restraint_v2.py` already named once, in a different restraint
experiment: "satisfying a restrained distance is not getting the position right." Two
intrapeptide distances constraining ten peptide Cα positions is a loose constraint; there may be
many conformations that satisfy P4-P5 and P4-P7 without resembling 7CIR's actual backbone
elsewhere. Recorded here plainly, not explained away and not treated as a verdict -- n=3 cannot
adjudicate "the restraint doesn't reach the real endpoint" any better than it could adjudicate
criterion 3. Both open questions point the same direction: only the properly-powered n=20/arm
pilot, scored with this same classifier, settles any of this.

## Added 2026-12-28, the full pilot (job 3719507, n=20/arm) -- decisive, and decisively negative

17 minutes of real GPU compute, 80 samples, every gate the smoke test used plus the new
classifier. **GATE 1 (chemical validity): 40/40 intact for both chemistries, EXIT 0.** Clean at
full scale, same as the final smoke test.

**GATE 2 / criterion 3, now with real power (sd over 20, not 3):**

| target | native arm | native residual (P4P5/P4P7) | forced arm | forced residual (P4P5/P4P7) | criterion 3 |
|---|---|---|---|---|---|
| SEP-native (3.321:7.729) | C | 0.177 / 0.028 | B | 0.535 / 0.062 | **holds** -- C beats B on both |
| SER-native (5.308:9.334) | A | 0.286 / 0.434 | D | 0.014 / 0.281 | **reverses** -- D beats A on both |

The n=3 smoke test's asymmetry was NOT noise. At n=20, with sds of 0.04-0.19 A (tight, not
noise-dominated), the same pattern holds in the same direction: the restraint can pull SEP
chemistry onto the SER-native target more precisely than native SER chemistry hits its own
matching target. Criterion 3 is confirmed MIXED, not resolved favorably -- it holds for one
target direction and fails for the other, and now there is enough power to say so with
confidence instead of shrugging at n=3.

**GATE 3 / criterion 1, the plan's primary, pre-registered endpoint -- decisively NOT met:**

| arm | input | restraint target | 7CIR-like fraction |
|---|---|---|---|
| A | SER | SER-native (matched) | 12/20 = 60% |
| B | SER | SEP-native (mismatched) | 8/20 = 40% |
| C | SEP | SEP-native (matched -- **the actual fix, if it worked**) | **0/20 = 0%** |
| D | SEP | SER-native (mismatched) | 2/20 = 10% |

Arm C -- native phosphorylated chemistry, restrained toward its own crystal-measured target,
the one arm the whole plan exists to validate -- is **0/20**. Not "no visible effect at small n":
a confirmed, full-power zero, the worst of all four arms. The smoke test's n=3 "0/3" was not a
sampling fluke waiting to resolve favorably at scale; it was already showing the real number.

**The two targeted scalar distances move exactly as designed (criterion 3's own numbers prove
it) and this has no connection to the groove-frame conformational classification criterion 1
actually measures.** This is the concern raised after the smoke test, now settled rather than
merely suspected: two intrapeptide distances constrain ten peptide Ca positions loosely enough
that satisfying them does not select for 7CIR's actual backbone. `score_restraint_v2.py`'s
lesson from a different restraint entirely -- "satisfying a restrained distance is not getting
the position right" -- is now confirmed for THIS restraint too, at the sample size that can
actually confirm it.

**A second pattern, unexplained, flagged rather than theorized about:** 7CIR-like fraction runs
A(60%) > B(40%) > D(10%) > C(0%) -- grouped by INPUT CHEMISTRY rather than by restraint target,
SER-input arms (A, B: 40-60%) land 7CIR-like far more often than SEP-input arms (C, D: 0-10%),
the opposite of what "the model should recognize its own phosphate" would predict. Per-sample
classification margins are often small (hundredths of an A between the two RMSDs), so the exact
percentages carry real sampling uncertainty, but the ORDERING and the gap between the SER-input
pair and the SEP-input pair are too large to be that noise alone. No mechanism is asserted here
-- this is exactly the kind of pattern this project has been burned by theorizing about on too
little data before (burial-explains-P6, the 4nnx "success"). Recorded as an open, flagged
observation, not a finding.

**Verdict: this restraint design, P4-P5 + P4-P7 scalar distances at w=0.25, does not achieve the
plan's primary success criterion.** It achieves clean chemistry and precise, confirmable control
of the two quantities it directly targets, and that is now proven at proper power -- but that
control does not reach the conformational classification the whole exercise was for. This is a
real negative result for the CURRENT design, not an underpowered maybe. Honest options from
here, none chosen yet: (a) a stronger weight, now that criterion 3 shows the restraint CAN
dominate geometry at w=0.25 for one target direction, so there may be room to push harder without
necessarily buying more chemical validity trouble; (b) restrain a quantity closer to the actual
classification axis (e.g. a per-position peptide-backbone RMSD term, not just two scalar
distances); (c) accept that two-point distance restraints are the wrong tool for this endpoint
and look elsewhere. Not decided here -- this entry reports the result, not the next direction.

## Added 2026-12-28, the OpenMM rerun on fixed coordinates (job 3719522) -- one claim reconfirmed, one new clean result

CPU-only, ran alongside the GPU pilot above, no allocation competition. Gated on the position/
topology fix actually being in the live files and on `openmm_interface_score.py --selfcheck`
passing before trusting any comparison.

**Found a fourth invalidated artifact while verifying "that was never run":** it had, in fact,
been run -- `openmm_interface_score.py` jobs 3712082/3712085, both 2026-12-24, both COMPLETED --
but file timestamps prove both predate the real fix by three days (`.orig_before_posbug_fix`
stamped 18:22 that day; the fix landed in the live files at Dec 27 15:35; these jobs ran
19:38-20:31 that same evening). Never written up or sent, so nothing to retract, but no valid
number to reuse either.

**Step A (energy-vs-RMSD correlation): reconfirmed null**, same conclusion as the retracted
report, but the actual numbers moved substantially (7dyn's rho sign flipped outright) -- the bug
mattered; this particular question's verdict happened to survive it.

**Step B (the real side-chain-resampling comparison Ernest asked for, 2026-12-24): a first valid
result.** 7CIR's own backbone, 36 paired resamples (same rotations both legs), native SEP vs the
same backbone dephosphorylated: **-570.28 kcal/mol mean paired difference, t=-5.60, p=2.6e-06,
Wilcoxon p=9.4e-06, 31/36 draws agree in direction.** Decomposed: **LJ unaffected (diff=0.33,
p=0.79), Coulomb carries essentially the whole effect (diff=-570.61, p=2.6e-06).** Entirely
electrostatic, directly answering what Ernest's own email suggested investigating. Full account,
caveats (one backbone, side-chain-only resampling, interface energy not binding free energy, no
per-residue decomposition yet): `RESULT_openmm_rerun_fixed_coordinates.md`.

## Added 2026-12-29, 7DYN fixed: the two phosphosites do not add (jobs 307f34a/685282e, 3721962)

Followed up both loose ends from the entry below directly rather than leaving them open.
**Magnitude gap (-570 vs -1241 for P4's effect on two backbones), checked geometrically**: the
grafted phosphate sits unusually close to Arg61 pre-minimization (1.57 A vs native 2.67 A) but
converges to statistically indistinguishable geometry after one resample+minimize cycle (1.8-2.0
A both ways, same single partner, no second basic residue in either case). Largely rules out a
graft artifact; the gap is most likely genuine backbone-dependent electrostatics, not a tool bug.

**7DYN's real bug, fixed.** Root cause confirmed: beta-2m's N-terminal residue is genuinely
unresolved in 7dyn's crystal, and `build_positions_and_topology` never filtered it before
building a `--sample true` topology. Fixed by dropping an entirely-unresolved residue from the
topology, but only when provably safe (chain start/end, never an internal gap createStandardBonds
would wrongly bridge) -- raises loudly instead of guessing on anything messier. No-op confirmed
on 7cir (identical 2.67 A selfcheck). Resubmitted (job 3721962): **all three legs now complete,
n_ok=24/24 each, zero errors.**

**Decisive result: the two sites do not add.** Removing P4 with P6 present: -64.58 kcal/mol,
p=0.63 (ns). Removing P6 with P4 present: -10.95, p=0.90 (ns). Both over an order of magnitude
smaller than either site's own solo effect (P4 alone: -570/-1242 depending on backbone, p<2e-7;
P6 alone: -489, p=0.0085) and neither distinguishable from zero at the same n=24 that cleanly
resolved both solo effects. A real interaction effect, not a power problem. Partial, honest
mechanism: Arg61 contacts P4's phosphate in 7dyn's native structure (2.79 A) and has no contact
with P6 at all within 7 A -- consistent with P6's null, but does NOT explain P4's own null
(removing the residue that does hold the salt bridge still costs nothing; something compensates,
not identified). Full account: `RESULT_site_specific_phosphorylation_electrostatics.md`.

## Added 2026-12-28, site-specific electrostatics on a second backbone (jobs 3720263, 3720504)

Confirmed resnums directly: 379=P4, 381=P6, same numbering across 7ciq (SER/SER)/7cir (SEP/SER)/
7dyn (SEP/SEP). Ran the reverse leg on 7CIQ's fully unmodified backbone: native vs each site
phosphorylated independently (first real end-to-end use of `--phosphorylate`).

**P4's effect replicates on a second backbone** (-1241.79 kcal/mol, p=1.9e-07, still entirely
Coulomb, LJ null) **but the magnitude does not match 7CIR's own removal effect** (-570.28) --
about 2.2x bigger, three honest candidate explanations not adjudicated (backbone-dependence, a
graft-geometry artifact given this is --phosphorylate's first real use, or add/remove not being
true mirror operations here). **P6 gets a real energetic test for the first time**: -489.11
kcal/mol, p=0.0085, smaller than P4's own effect on the same backbone (~2.5x) -- first
site-specific ranking, and a direct complement to `RESULT_p6_clash_mechanism.md`'s geometric-only
account. P6 also shows a small but significant LJ shift (p=1.24e-06) that P4 doesn't, flagged as
unexplained, not theorized about.

**Found a real, two-layer bug chasing 7DYN, and did NOT force a result past it.** Attempt 1
(job 3720264) crashed every leg with a ZeroDivisionError inside OpenMM's own
Modeller.addHydrogens; frame inspection traced it to beta-2m's N-terminal residue. A fixed-seed
jitter stopped that crash (attempt 2, job 3720504), but every resample then failed with
"Particle coordinate is NaN" (n_ok=0/24, all three legs, 100% failure -- not noise). Direct
distance checking found the real cause: that residue is genuinely unresolved in 7dyn's own
crystal (`is_present=False`/`resolved=False` in the processed structure, confirmed, not assumed
-- 7cir and 7ciq both have zero unresolved residues, which is why neither hit this), and
`build_positions_and_topology`/`run_one_backbone` never filters unresolved residues before
building a `--sample true` topology, so its placeholder coordinate (all 8 heavy atoms collapsed
to one identical point) gets treated as a real, physically impossible clash. **Checked directly:
Boltz's own predicted samples for this same residue are ordinary and well-formed, so today's
reconfirmed Step A correlation result is unaffected** -- this gap is specific to `--sample true`
on a record with any unresolved residue, which among 7cir/7ciq/7dyn is only 7dyn. The jitter
fix is kept (harmless, a reasonable defensive measure) but is not the real fix and was not
sufficient; the real fix (filtering unresolved residues out of the topology) is deliberately
NOT attempted here -- a change to shared, already-audited code that deserves its own careful
pass, not a rushed patch. **7DYN's site-additivity question remains open and undecided.**
Separately fixed: both new SLURM drivers exited 0 and printed "done" despite every leg failing
-- no exit-code check between legs; both now fail loudly. Full account:
`RESULT_site_specific_phosphorylation_electrostatics.md`.
