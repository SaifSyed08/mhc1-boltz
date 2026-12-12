# STATUS — read this first, before any work

**Rules.** Hard cap **120 lines** — if an edit would exceed it, delete something.
State only; each line points at its report. `reports/INDEX.md` indexes all 74.

## THE GOAL

Median peptide Cα RMSD **≤ 0.66 Å**, **< 5 records above 2.0 Å** (MHC-Fine's
published median on *their* set — to beat, not like-for-like). **Now: 0.728
held-out 69, 0.744 all 99. Not met.** `GOAL.md` Secondary: modified-residue
behaviour, only if it moves the RMSD or a defect-with-a-fix.

## LIVE — claims that currently stand

- **Typing damages placement, cause UNKNOWN.** Potentials ON (n=10), ester fine
  everywhere: `prune` **2.56**/0.609 < `off` 3.05/0.663 < `treatment` 3.45/0.931 <
  `sham` 4.30/1.823. 20/20 detachment was a `--no_potentials` artefact.
- **Phosphosites are NOT special — POSITION 4 is.** 17 phospho-pMHC-I vs **129
  ordinary 9-mers**: 142.6° vs **150.5°** from PPII, **p=0.75**; P4 ψ **R=0.345**
  vs 0.835. `RESULT_phosphosites_not_special.md`
- **Stock Boltz-1 is NOT prior-dominated there** (58 ordinary 9-mers, frame-free):
  predicted ψ spread **matches** crystal (R 0.304 vs 0.345), slope **+0.41
  [0.21,0.60]**, no bias. **7DYN's P4 error is at the population MEDIAN.**
  Pre-registered verdict **ambiguous → not claimed**. `RESULT_p4_is_a_position_problem.md`
- **TRAPS: use a position-matched null; never compare one structure to a CI on a
  population mean; check the varied feature has a nonzero weight.**
- **Restraint CONTENT moves the P4 phosphate**: sham 2.437 vs wide 1.924 within
  seed 202, exact p=2e-5 (Holm-surviving); v2 vs wide **−0.261 Å** at n=30,
  stratified p=0.0012, 3/3 seeds same sign. One of the two numbers a user gives
  is **discarded** (`contact_atom_z_embedder` col1 bit-exact zero); **which one is
  unresolved** — training hard-codes ch0=0, opposing the "min-only" reading.
  "Monotone throughout", null-vs-free equivalence and the token-confound claim are
  **withdrawn**. F3 **RESOLVED** (3672965): within-seed null−free **−0.129,
  p=0.47, CI [−0.46,+0.20] excludes the +0.261 content effect**, so presence+
  tokenization buy nothing. Seed effect on `free` alone **+0.149** — n=10 warning.
- **P4 cannot be sampled; P6 can.** `prune` n=200: P4 median 2.46, **0/200 <1.5 Å**
  (best-of-N dead); P6 **22/200 <1.0**; **0/200 good at both**; pepCα 0.623.
- **Best unconditioned config is `prune`**: P4 2.56 / P6 2.00 Å, vs `off` 3.05/3.24 and `treatment` 5.22/7.03.
- **Confidence cannot rank poses.** 0.28–4.64 Å spread inside pLDDT 0.007;
  ρ=−0.32 p≈0.17. Best-of-20 by confidence 1.66 Å; true best 0.28 Å.
- **Parent typing fixes peptide-bond geometry** (22/60 → 1/60; wrong parent costs
  24/60 clashes). `RESULT_typing_four_arms.md`
- **EPR ladder (typing OFF).** 7 crystals, one scaffold: **6/6 too exposed** —
  direction is the robust claim; magnitude **void**. `RESULT_epr_ladder_p4.md`
- **Single-sequence Protenix cannot fold MHC-I** (α1/α2 15–18 Å): inject real
  MSAs. `RESULT_protenix_msafree_fails.md`

## DEAD — do not re-derive, do not re-quote

- **Protenix restraints on the *default* ckpt** (real vs sham agree to 0.01–0.27 Å
  with demands 4 Å apart). `RESULT_protenix_constraint_dead.md`
- **The basin sweep** — init noise ≥4.81 Å swamps a ~6.8 Å effect; rebuild on σ.
- **"Chemically perfect phosphate"**; **"3× variance"**; **typing as a POSITION
  fix**; **charge for Glu63** (ASP→ASN +0.24 vs GLU→GLN −1.14: signs disagree).
- **RETRACTED "two dihedrals"** (χ2 a pseudo-torsion through a 4 Å non-bond);
  **"triangulation works"** (named NH2–O2P, crystal 5.045 Å; ladder n.s.);
  **"P4 prior reversion"** (referent = generic PPII, cos 0.998 with it; headline
  is the null's **median** — cos ≥ 0.988 arises 89.5% of the time, gap-closed
  0.279 vs claimed 0.275; ψ bimodal R=0.722; fails at P6; pre-Pro total).
- **TRAPS:** check **R** before any circular mean (my own rule, broken); a
  referent equal to the background explains nothing — use an **empirical** null,
  never uniform; a scorer that **mins over an atom set** cannot verify a
  one-atom restraint (reported "2.70" for a 5.045 Å pair).

## RUNNING

- Nothing. All jobs terminal. Steering-on eval is **impossible** on the hydra
  path (`RESULT_eval_cannot_steer.md`). **Nothing sent to Ernest or Dima.**

## NEXT, in order — presentation **Mon 15 Dec**, freeze Sun 20:00

1. **Read out 3672188** — if `v2` reproduces 0.58 Å vs `v2_sham` with correct
   restraints and `v2_wide` flat, there is a presentable positive result.
   If not, the deck is the methodological story only. **Then audit it.**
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
