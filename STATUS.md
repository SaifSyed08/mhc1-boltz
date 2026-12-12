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

- **P4 χ1 in `prune` is +37.1 ± 14.1° off**, unimodal (R=0.970) — but worth only
  **~0.7 Å** of 2.56 Å. χ1+χ2 exactly right still leaves **1.82 Å**; the
  **backbone frame contributes ~1.59 Å**, invisible to Cα distance.
  `RESULT_p4_two_dihedrals.md` **RETRACTED** — see its banner.
- **Typing damages placement, cause UNKNOWN.** With potentials ON (n=10) the
  ester is fine in every arm (OG–P 1.53–1.71 Å, 0/10 detached) yet the ranking
  holds: `prune` **2.56**/pepCα 0.609, `off` 3.05/0.663, `treatment`
  3.45/0.931, `sham` 4.30/1.823. The 20/20 detachment was an artefact of
  `--no_potentials`; the placement damage is real and now unexplained.
  `RESULT_typing_detaches_phosphate.md` (caveated)
- **RETRACTED: "triangulation works."** One restraint named ARG62:**NH2**–O2P
  (crystal **5.045 Å**) and demanded 2.2–3.2; the 2.70 I quoted was NH1–O3P.
  Also: arms differ in **tokens (404/412/430)**, the ladder is n.s., and the
  committed gate calls the real arm void. **Survives:** a restrained contact
  moves the phosphate **0.58 Å [0.47, 0.69], p≈1e-5**, matched sham, frame-free
  — but `tri` is satisfiable and `sham` is not. `RESULT_triangulation_works.md`
- **TRAP: a scorer that mins over an atom set cannot verify a restraint that
  names one atom.** It reported "Arg62 2.70" for a restraint on a 5.045 Å pair.
- **P4 cannot be sampled; P6 can.** `prune` **n=200**: P4 median 2.46,
  **0/200 < 1.5 Å** (n=20 spread reproduces ⇒ systematic, best-of-N dead); P6
  **22/200 (11%) < 1.0 Å**; **0/200 good at both sites**. Peptide Cα median
  **0.623 Å**. `RESULT_p4_floor_and_conditioning.md`
- **Best unconditioned config is `prune`** (P4 2.56 / P6 2.00 Å) over `off`
  (3.05/3.24) and our `treatment` (5.22/7.03).
- **Confidence cannot rank poses.** The whole 0.28–4.64 Å spread sits inside
  pLDDT 0.007; ρ=−0.32, n=20, p≈0.17. Best-of-20 by confidence gives 1.66 Å
  where the true best is 0.28 Å.
- **Parent typing fixes peptide-bond geometry.** 22/60 → 1/60, sham arm, and the
  wrong parent costs 24/60 clashes. `RESULT_typing_four_arms.md`
- **EPR ladder (typing OFF).** Seven crystals, one scaffold, chemistry only at
  P4: **6/6 too exposed** — one-directional bias is the robust claim. Magnitude
  **void** (self-occlusion); SASA un-audited. `RESULT_epr_ladder_p4.md`
- **Single-sequence Protenix cannot fold MHC-I** (α1/α2 15–18 Å): always inject
  real MSAs. `RESULT_protenix_msafree_fails.md`

## DEAD — do not re-derive, do not re-quote

- **CLOSED: Protenix restraints dead on the *default* ckpt** — real vs sham,
  demands 4 Å apart, agreed to 0.01–0.27 Å. **Trap:** constraint *presence*
  alone shifts it 2.71 Å; compare to present-different-content, never free.
  `RESULT_protenix_constraint_dead.md`
- **VOID: the basin sweep.** f ≤ 0.7 init noise ≥ 4.81 Å vs a ~6.8 Å effect;
  pure-noise arm closest truth; f=0.9 corrupt. Rebuild on **σ, not f**.
- **"Chemically perfect phosphate"**; **the "3× variance" ratio** (confounded).
  `RESULT_rigid_group_test.md`
- **Typing as a POSITION fix**; **the charge story for the Glu63 gap**
  (isosteric pairs disagree in sign: ASP→ASN +0.24, GLU→GLN −1.14 Å).
- Also dead: **`p=8.7e-06` / "28% of magnitude" / "Spearman 1.000"** (ρ=1.000 on
  n=3 has p=0.33); **7CIS as evidence** (groove register +1, sequence not
  shifted — say groove-slot); **"EPR receptor chains differ"** (byte-identical);
  **our 2.3–3.2 Å P-atom error as novel** (= Soultana's published 2.0 Å bar).

## RUNNING

- Nothing. All LS6 jobs terminal; χ1/χ2 audit done (report retracted). **Nothing sent to Ernest or Dima.**

## NEXT, in order — presentation **Mon 15 Dec**, freeze Sun 20:00

1. **Clear the χ1 audit**, then decide what goes in the deck.
2. **Generalise χ1 to the EPR set** — seven crystals now on LS6, SER at P4 in
   two records and SEP in three: the matched same-position control one record
   cannot give. Solo dumps lack atom names; map to the crystals geometrically
   via `true` and verify the match is bijective at ~0 Å. No scipy in
   `.venv-sasa`.
3. **Boltz-1's own steering potentials** — `fk_steering` / `guidance_update` are
   `false` in every config we have run; the native lever, still untried.
4. Rescore the EPR ladder batch-free on a matched convention; magnitude void.
5. Fix the contact census (91/108/10 are pairs → unique 52/67/6, "6×" → 4.1×),
   the B-factor atom set (2.71 is side-chain), and two self-contradicting reports.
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
