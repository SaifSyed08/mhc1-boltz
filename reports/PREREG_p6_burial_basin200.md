# PRE-REGISTRATION: P6 burial as a state discriminator in the 200-sample basin run

Written before computing. 2026-12-21.

## Method, identical to pred_sasa.py / pred_sasa_engines.py

`burial = 1 - SASA(residue, in complex) / SASA(residue, peptide alone)`. Lee-Richards,
probe 1.4 A, 100 slices, shared SER/SEP atom set {N, CA, C, O, CB, OG}. Reference state is
the same coordinates with the MHC chains deleted. Atom order is reconstructed by the
tokenizer walk over `data/processed/structures/7cir.npz` and VERIFIED against the dump's own
`true` array (Kabsch residual must be < 0.01 A), exactly as `pred_sasa.py` does — not assumed.

Scored on the 200 **7CIR-conditioned** samples from jobs 3684866-69 (50 per seed block
16/17/18/19). Position 6 is unmodified SER in every one of these 200 samples by construction
(the 7CIR input chemistry has only P4 phosphorylated), so the "keep vs. drop the target's own
phosphate as occluder" ambiguity documented in `RESULT_sasa.md` does not apply to this
computation at all — there is no phosphate at position 6 to keep or drop here. It matters
only for the crystal REFERENCE values, below.

## Crystal references, verified before trusting them

7CIR 0.944 confirmed independently just now via `pser_sasa.py --position 6` (exact match).
7DYN's crystal reference is convention-dependent: `pser_sasa.py`'s own default (phosphate
dropped) gives **0.043**, not 0.109 — `RESULT_sasa.md:105-147` already resolved this
exact discrepancy and ruled that **0.109 is correct under the `pred_sasa.py` pipeline
convention** (phosphate kept as occluder), which is the convention this script uses. So
0.109 is the right number for this comparison, confirmed from the project's own prior
correction, not freshly assumed.

## Control required before any correlation is trusted

The dump's own `true` (7CIR crystal, re-scored through this exact pipeline) must reproduce
0.944. If it does not, the pipeline is wrong and nothing below means anything.

## Hypotheses, fixed now

1. **Spearman rho(P6 burial, AA)** where AA = peptide Cα RMSD to 7CIR's own crystal
   (`score_state_contrast.py` convention, already computed and audited for the clustering
   report). Predicted sign: negative — more 7CIR-like backbone should mean more buried P6,
   since 7CIR's own P6 is buried (0.944) and 7DYN's is not (0.109).
2. **Spearman rho(P6 burial, Delta)** where Delta = AA - AB (AB = RMSD to 7DYN). This is the
   quantity that actually matters for the state question: more negative Delta means more
   7CIR-like relative to 7DYN. Predicted sign: positive (more 7CIR-like relative position
   -> more negative Delta -> paired with higher burial, so burial and Delta should move in
   OPPOSITE directions -- i.e. rho(burial, Delta) is predicted NEGATIVE, same logic as (1)).
3. **9-sample near-7CIR group (AA<1.50) vs. the other 191.** Reported descriptively (mean,
   median, IQR) plus a two-sided Mann-Whitney U test (n=9 is too small for a t-test's normal
   assumption). **This group's "clustering" claim was retracted earlier tonight** (the
   adversarial six-point attack found it does not survive a distance-matched null) — it is
   reported here purely as a pre-existing descriptive subset (lowest 9 AA values), not as
   a demonstrated mode, and the write-up will say so.

## The caveat Saif flagged, stated here so it cannot be dropped later

**P6 burial was never in the six-feature selector panel, and unlike those features it is a
state discriminator BY CONSTRUCTION**: the two crystal end-states are already known to differ
by 0.835 in this exact quantity (0.944 vs 0.109), so finding that it correlates with
Delta is not evidence of a newly-discovered predictive feature — the two states were already
known to differ there. The genuinely open empirical question is narrower: does the DIFFUSION
MODEL's own sample population preserve this relationship (i.e., is a sample's P6 burial
actually coupled to its backbone conformation in the way the two endpoints are), or is burial
free to vary independently of backbone RMSD within the model's output distribution (e.g.
because many samples are chemically broken and burial on broken geometry may not track
anything)? A strong rho answers that narrower question; it does not discover a new selector.

## Decision rule, fixed now

|rho| > 0.3 at p < 0.05 (both tests, Holm-corrected for 2 comparisons) counts as a real
coupling. Below that, burial and backbone state are reported as decoupled in this ensemble.
