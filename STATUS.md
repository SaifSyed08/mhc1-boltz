# STATUS — read this first, before any work

**Rules.** Hard cap **120 lines** — if an edit would exceed it, delete something.
State only; each line points at its report. `reports/INDEX.md` indexes all 74.

## THE GOAL

Median peptide Cα RMSD **≤ 0.66 Å**, **< 5 records above 2.0 Å** (MHC-Fine's
published median on *their* set — to beat, not like-for-like). **Now: 0.728
held-out 69, 0.744 all 99. Not met.** `GOAL.md` Secondary: modified-residue
behaviour, only if it moves the RMSD or a defect-with-a-fix.

## LIVE — claims that currently stand

- **Typing damages placement, cause UNKNOWN.** Potentials ON (n=10): `prune`
  **2.56**/0.609 < `off` 3.05/0.663 < `treatment` 3.45/0.931 < `sham` 4.30/1.823.
- **Phosphosites are NOT special — POSITION 4 is.** 17 phospho vs 129 ordinary
  9-mers: 142.6° vs 150.5° from PPII, p=0.75. `RESULT_phosphosites_not_special.md`
- **Stock Boltz-1 is NOT prior-dominated there** (58 ordinary 9-mers): ψ spread
  matches crystal, slope +0.41 [0.21,0.60]; 7DYN's P4 error is at the population
  MEDIAN. Pre-registered verdict **ambiguous**. `RESULT_p4_is_a_position_problem.md`
- **THE PHOSPHATE IS CONTROLLABLE, and CONTENT does it.** Position metric,
  groove-180, 7DYN, seed 202, n=10/arm: P error `free` **2.725** → `v2`
  **1.659 Å** (exact p=1.08e-5, **Holm 9.7e-5**) = **39% of the error removed**.
  `v2`−`sham` **−0.778 Å, Holm 0.0028** at matched pairs and token count;
  `null`−`free` **+0.020, p=0.88** (presence buys nothing). Peptide Cα −0.170,
  p=0.34 — pose not wrecked. **`v2`−`wide` −0.265, p=0.134: the right number is
  NOT shown to beat any small min.** `RESULT_phosphate_is_controllable.md`
- **The inference path reads `min_distance`.** `wide` vs `null` differ in nothing
  but min (2.0 vs 0.0; max 30.0 both) and differ **0.821 Å, p=1.08e-5**. Max-only
  predicts them identical, so max-only is refuted *at inference*; the training-code
  argument for max-only concerned training and v0.5.0's training code is off disk.
- **UPPER BOUND, NOT A METHOD** — the demand was the crystal's own distance.
  Prospective arms (`g63_prior`: Arg62 per Zhao et al., ideal-geometry 3.8–4.3 Å,
  +0.47 Å off the true 3.334) running as 3673152/3673153.
- **P4 cannot be sampled; P6 can.** `prune` n=200: P4 median 2.46, **0/200 <1.5 Å**
  (best-of-N dead); P6 **22/200 <1.0**; **0/200 good at both**. `prune` is also
  the best unconditioned config (P4 2.56 / P6 2.00 vs `off` 3.05/3.24).
- **Confidence cannot rank poses.** 0.28–4.64 Å inside pLDDT 0.007; ρ=−0.32.
- **Parent typing fixes peptide-bond geometry** (22/60 → 1/60; wrong parent
  24/60). But it **collapses the SEP's 10 tokens to 1**, so identity and
  side-chain representation cannot be varied independently in Boltz-1.
  `RESULT_typing_four_arms.md`, `RESULT_typing_collapses_tokens.md`
- **EPR ladder (typing OFF).** 6/6 too exposed; direction robust, magnitude **void**.
- **Single-sequence Protenix cannot fold MHC-I** (α1/α2 15–18 Å): inject MSAs.

## DEAD — do not re-derive, do not re-quote

- **Protenix restraints on the *default* ckpt** (real vs sham agree to 0.01–0.27 Å
  with demands 4 Å apart). `RESULT_protenix_constraint_dead.md`
- **The basin sweep** — init noise ≥4.81 Å swamps a ~6.8 Å effect; rebuild on σ.
- **"Chemically perfect phosphate"**; **"3× variance"**; **typing as a POSITION
  fix**; **charge for Glu63** (ASP→ASN +0.24 vs GLU→GLN −1.14: signs disagree).
- **RETRACTED**: "two dihedrals" (χ2 through a 4 Å non-bond); "triangulation
  works" (named NH2–O2P, crystal 5.045 Å); "P4 prior reversion" (referent = the
  background). Reasons in the reports; do not re-derive.
- **TRAPS:** check **R** before any circular mean (my own rule, broken); a
  referent equal to the background explains nothing — use an **empirical** null,
  never uniform; a scorer that **mins over an atom set** cannot verify a
  one-atom restraint (reported "2.70" for a 5.045 Å pair).

## RUNNING

- **3673150** restraint seed-303 replication, all 5 arms. **3673152/3673153**
  prospective `g63_prior`/`g63_prior_sham`, seeds 202/303. Watchers armed.
- Steering-on eval is **impossible** on the hydra path
  (`RESULT_eval_cannot_steer.md`). **Nothing sent to Ernest or Dima.**

## NEXT, in order — presentation **Mon 15 Dec**, freeze Sun 20:00

1. **DONE** (3672188 read out; `RESULT_phosphate_is_controllable.md`). Next:
   read out 3673150/3673152/3673153, then **audit the whole restraint story**.
   The prospective arm is what decides whether this is a method or a bound.
2. **Read out 3672192/3672193**; if steering-ON OOMs, rerun with fewer
   `diffusion_samples`, never fewer records.
3. **Predictions for the 7 EPR records**, to test the φ error per record rather
   than on 7DYN alone. The eval path dumps no atom names, so either map
   geometrically via `true` (verify bijective at ~0 Å; no scipy in `.venv-sasa`)
   or run `boltz predict` with its own inputs. **The only route to a
   multi-record MODEL claim.**
4. **Explain why typing costs placement with the ester intact** — the mechanism
   is now unknown (`prune` 2.56 vs `treatment` 3.45, pepCα 0.609 vs 0.931).
5. Rescore the EPR ladder batch-free on a matched convention; magnitude void.
6. Reconcile LS6 with origin (**50 behind**); `diffusion.py` docstring; guard
   basin truncation when steering is on.

## TRAPS — each has already cost a run

- **Use a position-matched null; never compare one structure to a CI on a
  population mean; check the varied feature has a nonzero weight.**
- **Grep the reports before quoting a number or choosing a config.** n=5
  underpowered, `USE_MSA=false` fatal, best-of-100 done — all three repeated.
- **A flat negative means check the index.** EPR's modification is at P4, not 6.
  Index PTM scaffolds by `seqid`, never by position in a filtered list — an
  `is_amino_acid` filter drops E7P/OSE and shifts everything by one.
- **"COMPLETED" ≠ did the work.** A 1-second job printed *"already done,
  skipping"*. Verify outputs, not exit states.
- **A channel that changes the output is not one that works.** Different outputs
  from different inputs is circular — demand a control that *must* deform the
  output, plus same-input-twice. Check the feature is **enabled**, not parsed.
- **Patches are env-gated, default off, and some act only at parse time.**
- **Cite line numbers you just read.** Four reports cited `pser_sasa.py:152`, a
  `sys.exit`, for months; the reference is line 182.
- **Two burial conventions exist.** 0.109 is the one to quote for a single
  record (`RESULT_sasa.md`), but never for a cross-chemistry contrast — the
  phosphate occludes its own OG, which inflated an EPR effect by ~74%.
- **Burial is a projection; measure distance.** Typing "improved position" by
  burial while moving the phosphate 3.8 Å further away.
- **Evaluate a pre-registered check on a DIFFERENT observable** than its claim.
- **Knowing a flag is set ≠ knowing what it disables.** `--no_potentials` was on
  every chem run; it is the *only* consumer of `rdkit_bounds_constraints`, which
  carry the OG–P ester bound. Upstream defaults it ON.
  `RESULT_potentials_were_off.md`. **TRACED: val99's 0.728 Å shares it** — never
  quote it beside MHC-Fine's 0.66 without saying steering was off.
- **Don't fight the patch-state guard** — declare a new named state.
- **A control must be satisfiable, not merely extreme** — a live channel may
  rightly ignore an impossible demand, and silence then means nothing. And
  **satisfying a restrained distance ≠ getting the position right** (2.14 Å of
  distance bought 0.42 Å of position).
- **Never swallow an exception around a scorer**, and **check a bond exists
  before quoting a torsion through it** — the two bugs that cost a retraction.
