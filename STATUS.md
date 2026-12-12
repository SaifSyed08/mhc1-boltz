# STATUS — read this first, before any work

**Rules.** Hard cap **120 lines** — if an edit would exceed it, delete
something. State only, no derivations; each line points at its report.
`reports/INDEX.md` indexes all 74. Updated **2026-12-12**.

## THE GOAL

Median peptide Cα RMSD **≤ 0.66 Å** with **< 5 records above 2.0 Å**
(MHC-Fine's published median on *their* test set — a target to beat, not
like-for-like). **Now: 0.728 Å held-out 69, 0.744 all 99. Not met.** `GOAL.md`
Secondary: explain and fix modified-residue behaviour — but `GOAL.md` says *do
not let mechanism work become the project*; it needs a reason if it moves
neither the RMSD nor a defect-with-a-fix.

## LIVE — claims that currently stand

- **Typing damages placement, cause UNKNOWN.** Potentials ON (n=10): ester fine
  in every arm (OG–P 1.53–1.71, 0/10 detached) yet `prune` **2.56**/0.609 <
  `off` 3.05/0.663 < `treatment` 3.45/0.931 < `sham` 4.30/1.823. The 20/20
  detachment was a `--no_potentials` artefact; the damage is real, unexplained.
  `RESULT_typing_detaches_phosphate.md` (caveated)
- **The P4 error is PRIOR REVERSION.** P4 φ off **+24.0° [18.6, 29.3]** (4.6×
  the 5.26° unmodified median) — and the (φ,ψ) error is **8.9° from parallel**
  with 7DYN-P4 → canonical ≈(−64,+148), closing **27.5%** of a 140° gap. 7DYN's
  **P6 is already canonical** (17.6°) and is predicted well. Frame vs side chain
  are **indistinguishable** (~half each) — "1.59 Å biggest term" was never
  measured. `RESULT_epr_p4_phi_conserved.md`, `RESULT_p4_backbone_dihedrals.md`
- **Channel reads `min_distance` ONLY** (`max_distance` weight col is bit-exact
  zero). P4 error monotone in bound error: 0.498/1.885/3.502 → **1.659/1.924/2.437**
  (seed 202), frame-free. **No presence-only control existed**; 3672277 runs it.
- **TRAP: check the varied feature has a nonzero weight before comparing arms.**
- **P4 cannot be sampled; P6 can.** `prune` **n=200**: P4 median 2.46, **0/200
  < 1.5 Å** (systematic, best-of-N dead); P6 **22/200 < 1.0 Å**; **0/200 good at
  both**; pepCα median **0.623 Å**. `RESULT_p4_floor_and_conditioning.md` §1
- **Best unconditioned config is `prune`**: P4 2.56 / P6 2.00 Å, vs `off` 3.05/3.24 and `treatment` 5.22/7.03.
- **Confidence cannot rank poses.** A 0.28–4.64 Å spread inside pLDDT 0.007;
  ρ=−0.32, p≈0.17. Best-of-20 by confidence: 1.66 Å; true best 0.28 Å.
- **Parent typing fixes peptide-bond geometry** (22/60 → 1/60; wrong parent
  costs 24/60 clashes). `RESULT_typing_four_arms.md`
- **EPR ladder (typing OFF).** Seven crystals, one scaffold, chemistry only at
  P4: **6/6 too exposed** — one-directional bias is the robust claim. Magnitude
  **void** (self-occlusion); SASA un-audited. `RESULT_epr_ladder_p4.md`
- **Single-sequence Protenix cannot fold MHC-I** (α1/α2 15–18 Å): inject real
  MSAs. `RESULT_protenix_msafree_fails.md`

## DEAD — do not re-derive, do not re-quote

- **Protenix restraints on the *default* ckpt** (real vs sham agree to 0.01–0.27 Å
  with demands 4 Å apart). `RESULT_protenix_constraint_dead.md`
- **The basin sweep** — init noise ≥ 4.81 Å swamps a ~6.8 Å effect; rebuild on **σ, not f**.
- **"Chemically perfect phosphate"**; **"3× variance"** (confounded). `RESULT_rigid_group_test.md`
- **Typing as a POSITION fix**; **charge for Glu63** (ASP→ASN +0.24 vs GLU→GLN −1.14: signs disagree).
- **RETRACTED "two dihedrals"** (χ2 was a pseudo-torsion through a 4 Å non-bond)
  and **RETRACTED "triangulation works"** (one restraint named NH2–O2P, crystal
  5.045 Å, demanded 2.2–3.2; tokens 404/412/430; ladder n.s.). See their banners.
- **TRAP: a scorer that mins over an atom set cannot verify a restraint that
  names one atom** — it reported "Arg62 2.70" for a demand on a 5.045 Å pair.
- **`p=8.7e-06`**, **"28% of magnitude"**, **"Spearman 1.000"**; **7CIS as evidence**
  (register +1); **"EPR receptor chains differ"**; **our P error as novel** (= Soultana's 2.0 Å).

## RUNNING

- **3672188** corrected triangulation: `v2` (restraints at TRUE crystal values),
  `v2_sham` (+4 Å), `v2_wide` (presence-only, token-matched), seed 202.
- **3672192 / 3672193** paired val99: same ckpt, steering OFF vs ON — decides
  whether 0.728 Å needs a qualifier beside MHC-Fine's 0.66.
  **Nothing sent to Ernest or Dima.**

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
