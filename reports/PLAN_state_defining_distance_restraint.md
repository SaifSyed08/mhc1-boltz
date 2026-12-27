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

Not yet implemented. Needs: (a) the two distance-restraint terms as pure functions
(numpy/torch dual-mode, unit-tested with mutants, same convention as `src/clash_guidance.py`
once that is itself audited clean), (b) results from the in-flight confound audit on the
splice/patch work and the clash-guidance code audit, since both bear on whether this
project's current restraint-injection pattern is trustworthy before adding a third
restraint type to it. Holding implementation until those two return.
