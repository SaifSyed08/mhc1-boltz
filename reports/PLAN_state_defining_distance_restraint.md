# Plan: restrain the two state-defining intramolecular distances this session measured from real crystals, instead of a generic phosphate/clash target

2026-12-27. Design only — nothing in this document has been run. Pre-registered before
any GPU time, following this project's standing convention (see PLAN_clash_guidance_pilot.md).

## Why this, and why now

Every restraint/guidance arm tried so far (contrast guidance, clash-clearance guidance,
bond/plane/whole-residue projection) targets either an amplified phospho-vs-unphospho
*difference* in the model's own output, or a generic physical defect (clash, bond length).
None of them targets a *crystal-measured, state-dependent geometric quantity* directly.
This session measured two from real deposited coordinates (not inferred, not from a
report — read off `~/work/structures/7ciq.cif` / `7cir.cif` directly):

- **Intrapeptide P4–P5 distance**: 5.308 Å in 7CIQ (SER, no real contact) vs **3.321 Å**
  in 7CIR (SEP, real salt-bridge distance). Purely intrapeptide — invisible to
  `openmm_interface_score.py`'s interface-only scorer by construction.
- **P4–P7 Cα span**: 9.334 Å (7CIQ) vs **7.729 Å** (7CIR), a 1.604 Å contraction. Already
  validated to generalize across the full 100-sample Boltz pool this session
  (t=3.42, p=9.2e-4 between geometric classes; Spearman rho=0.796 vs classification margin)
  — this is not a two-structure coincidence.

This is Ernest's own standing ask — "force the phosphopeptide into the correct conformation
by any means, he suggested restraints explicitly" — but aimed at a target this project has
now actually verified against ground truth, rather than a generic one.

## Mechanism

Reuse the existing per-step additive injection point in `AtomDiffusion.sample()`
(`patches/contrast_guidance_patch.py` / the clash-guidance pilot's intended reuse of the
same point) with a flat-bottom harmonic restraint on two scalar distances, composed with
`bond_projection.py` exactly as the clash-guidance plan specifies (restraint nudge, then
bond projection, every step). Two independent restraint terms:
1. P4(phosphate O / Ser OG)–P5(Arg NE) distance -> target depends on the arm (see below).
2. P4–P7 Cα–Cα distance -> target depends on the arm.

## Pilot design — a 2x2 with a built-in state-mismatch control

| arm | input chemistry | restraint target | prediction |
|---|---|---|---|
| A | SER (unphospho) | SER-native (5.3 Å / 9.33 Å) | near-baseline — restraint matches what's already there |
| B | SER (unphospho) | **SEP-native** (3.3 Å / 7.73 Å) — mismatched | the real test: can a restraint alone force the wrong-chemistry input into the other state's geometry, and does it stay chemically valid? |
| C | SEP (phospho) | SEP-native (3.3 Å / 7.73 Å) | this is the actual fix if it works — does restraining the state Boltz already has the sequence for push more samples into the 7CIR-like geometric class? |
| D | SEP (phospho) | **SER-native** (5.3 Å / 9.33 Å) — mismatched | symmetric negative control to B |

n=20/arm, matched keyed noise across all 4 (vary only the restraint target, per
run-hygiene-rules principle 7). Classify every output sample with the existing
groove-frame RMSD classifier (`pool_classify.py`'s method) — 7CIQ-like vs 7CIR-like — as
the primary endpoint, not a proxy metric.

## Success criteria, fixed now

1. Arm C must shift the 7CIQ-like/7CIR-like split significantly toward 7CIR-like relative
   to unrestrained SEP sampling (currently 8/50 = 16% land 7CIR-like).
2. Arm C's chemically-valid fraction (bond-length gate, `check_chem_validity.py`) must not
   collapse relative to unrestrained — this project's own history (whole-residue
   projection, contrast guidance) shows restraints routinely buy geometry by breaking
   molecules; that failure mode must be checked, not assumed away.
3. **The decisive control**: arm B's shift must be SMALLER than arm C's, and/or arm B's
   chemical validity must degrade MORE than arm C's for the same nudge magnitude. If arm B
   (wrong chemistry, forced target) succeeds as well as arm C, the restraint is just
   overpowering the model's own geometry regardless of correctness, and "recovery" is the
   wrong word for whatever arm C does.
4. Report the full distribution per arm, not just the mean — per this project's
   mean-vs-distribution rule.

## What this does NOT attempt

No claim about restraint weight tuning (one weight, chosen small per the clash-guidance
plan's own lesson about contrast guidance breaking backbone geometry at w=2-4), and no
claim of generalization past this one pair until held out on 7DYN/7CIS or the EPR family.

## Status

2026-12-27, updated. Both gates this plan was held on have returned:
- The splice/patch confound audit found a real issue (`pocket_feature`, a coordinate-derived
  channel outside the declared boundary tensors) -- confirmed inert for every pair reported so
  far, now actively guarded going forward. See LEDGER section "Phase 2" kickoff + its resolution.
- The clash-guidance code audit found 3 real defects in `src/clash_guidance.py` (none had
  touched GPU) -- fixed, re-tested, committed `9d3496c`. The SAME independent audit covered
  this plan's own math + atom lookup (`src/state_restraint.py`) and found nothing: cleared to
  build the sampler patch on.

Done: (a) the two distance-restraint terms as pure functions, numpy/torch dual-mode,
unit-tested with mutants (commit `4aac1cb`); the feats-based atom-index lookup for P4's
phosphate-O/Ser-OG, P5's Arg NE, and P4/P7's CA atoms (commit `a79ca63`); independent audit of
both, clean (this entry).

Also done: the sampler patch (`patches/state_restraint_patch.py`, commit `12d55e0`) and a
small smoke test (`scripts/ls6_staterestraint_smoke.slurm`, n=3/arm, w=0.25 untuned) to validate
the mechanism on the real model before committing to the full pilot. First run (job 3718881)
caught a real bug -- the per-step nudge was spliced inside bond_projection's own gate, making it
silently depend on bond_projection being separately enabled, so it never fired. Fixed (both this
patch and clash_guidance_patch.py, which had the identical defect) and re-run (job 3718947,
commit `e967fdb`/`b39688f`; full account in LEDGER).

The re-run shows the mechanism works, with one caveat that needs closing before trusting it
further. All 200 steps nudged in every arm; the two mismatched-target arms (B, D) land close to
the OTHER chemistry's target, not their own input chemistry's -- e.g. arm B (unphosphorylated
input, restrained toward the SEP-native target) achieves P4-P5=3.830/P4-P7=7.609 A against a
3.321:7.729 A target, nearly as close as arm C's own-chemistry 3.453:7.749. The restraint can
genuinely override what the input chemistry alone would produce, on both distances, in both
directions. But `scripts/check_chem_validity.py` against all 12 output structures found the
"none"-input arms (A, B) 6/6 chemically intact, while the "sep4"-input arms (C, D) are only 2/6
intact -- 4 samples have a stretched C4-N5 backbone bond (1.53-1.56 A, against the valid
1.20-1.45 A). The failure tracks INPUT CHEMISTRY (sep4 vs none), not restraint TARGET (C and D
fail about equally despite opposite targets), which points at an interaction between the
restraint and the phosphorylated residue specifically, rather than at which state it's pulling
toward -- but this has NOT been isolated from a possible pre-existing issue: no restraint-off
sep4 control has been run on this exact boltz-src state (carry + bondproj + staterestraint) to
check whether sep4 input alone, with the restraint OFF, already shows this stretch. This
project has an older, related finding (double-phospho sep4_sep6, 0/20 intact, min bond 0.972 A,
collapsed not stretched) from a much earlier boltz-src state, which is suggestive but not a
clean comparison -- different chemistry (single- vs double-site), different failure direction
(stretched vs collapsed), different patch state.

**2026-12-28, resolved.** The restraint-off sep4 control ran (job 3719222): same stretch
(1.543, 1.528 A), same ~1/3 intact rate. The restraint is exonerated -- not the cause. Root
cause found by name: `BOLTZ_BOND_PROJECT` was never turned on in either smoke-test run (`_bp`
was `None`), and `RESULT_bond_projection_fixes_the_gate_not_the_backbone.md` already measured
that C-N projection alone takes a phosphorylated input's intact rate to ~96%. Added
`BOLTZ_BOND_PROJECT=cn BOLTZ_BOND_SIGMA_MAX=30` to the smoke test (matching every other script
that enables it) and resubmitted as job 3719439, pending at time of writing.

**2026-12-28, smoke test closed.** Job 3719439: 12/12 chemically intact (EXIT 0, after
excluding the stale restraint-off control's own output from the same directory tree, which had
inflated an initial check to 7/9). The restraint's directional effect is unchanged from the
pre-fix run -- it composes cleanly with bond_projection, as the patch's step-ordering was
designed to ensure.

Checked this plan's own decisive criterion 3 (native chemistry must beat forced chemistry at
the same target) against both target directions: holds for the SEP-native target (arm C
residual 0.131/0.022 A beats arm B's 0.510/0.120 A) and REVERSES for the SER-native target (arm
D residual 0.025/0.229 A beats arm A's 0.255/0.457 A). Mixed, at n=3/arm -- reported as
unresolved, not explained away; the smoke test was never powered to settle criterion 3, only to
check the mechanism fires and stays chemically valid, which it now does. Full account and the
residual table: LEDGER, 2026-12-28 continued entry.

**Decision: go straight to the full n=20/arm pilot, not a weight sweep.** Tuning w would tune a
quantity criterion 3 hasn't been shown to behave correctly under at any weight; proper power is
the actual prerequisite. w=0.25 carries forward unchanged, still explicitly untuned.

**2026-12-28, the classifier is built, and the smoke test's own output is not as clean as it
looked.** `pool_classify.py` does not exist anywhere in this repo (checked directly, Mac and
LS6) -- that name referred to a method, not a script. Built `scripts/score_restraint_pilot.py`
as a thin adapter over `structio.py`'s already-audited `pep_rmsd_framed`, since the existing
groove-classification code (`score_phosbench.py`/`cross_error_matrix.py`) is coupled to the
custom eval harness's NPZ dump format, not the raw PDBs this pilot's driver produces.
Self-tested (with a deliberate reversed-argmin mutant) and verified against real data.

Ran it against job 3719439's own samples at no GPU cost. Result: arm C -- native SEP chemistry,
restrained toward its own crystal-measured target -- classifies **0/3 7CIR-like**, no different
from the other three arms. The two targeted distances move correctly (shown three times now);
the overall conformational classification the plan's criterion 1 actually asks about does not
visibly move. At n=3 this cannot be called a null result, but it is not nothing: the arm this
plan most needs to work shows no visible effect on the metric that matters, only on the scalars
standing in for it. Full account: LEDGER, 2026-12-28, the "harder question" entry.

**2026-12-28, PILOT RUN (job 3719507, n=20/arm). Outcome: criterion 1 not met. Closed as a
negative result for this design.**

GATE 1 (chemical validity): 40/40 both chemistries, EXIT 0.

GATE 2 / criterion 3, now powered (n=20, not 3): CONFIRMED mixed, not noise. Holds for the
SEP-native target (arm C residual 0.177/0.028 A beats arm B's 0.535/0.062 A). Reverses for the
SER-native target (arm D residual 0.014/0.281 A beats arm A's 0.286/0.434 A). Same direction the
smoke test saw at n=3; now with tight sds (0.04-0.19 A), so this is a real property of the
restraint, not sampling noise.

GATE 3 / criterion 1, the plan's primary success criterion -- **not met**: arm C (native SEP
chemistry, restrained toward its own crystal-measured target -- "the actual fix, if it worked")
classifies **0/20 7CIR-like**. Worse than every other arm, including both mismatched controls
(B: 8/20, D: 2/20) and the matched-SER arm (A: 12/20). The two targeted scalar distances move
exactly as intended (criterion 3's own numbers prove this) and that control has no measurable
connection to the groove-frame conformational classification this plan was built to move. Full
numbers, and a flagged-not-theorized-about secondary pattern (7CIR-like fraction tracks INPUT
chemistry, not restraint target, with SER-input arms far ahead of SEP-input arms): LEDGER,
2026-12-28, "decisive, and decisively negative" entry.

**Bottom line.** This restraint design -- flat-bottom harmonic restraints on P4-P5 and P4-P7
distances, w=0.25 -- achieves clean chemistry and precise, confirmed control of the two
quantities it directly targets, and does not move the actual conformational state this plan
exists to produce. A real negative result at proper power, not an underpowered maybe. Honest
options from here, NONE chosen or run yet: (a) a stronger weight -- criterion 3 shows the
restraint can dominate geometry at w=0.25 for one target direction, so there may be room to push
harder; (b) restrain something closer to the classification axis itself (e.g. a per-position
peptide-backbone term) rather than two scalar distances; (c) conclude two-point distance
restraints are the wrong tool for this endpoint. This document does not pick one.
