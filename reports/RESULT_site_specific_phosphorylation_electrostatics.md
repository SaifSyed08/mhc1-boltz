# Does each phosphosite's electrostatic contribution replicate across backbones, and what does P6 look like on its own?

2026-12-28. Follow-on to `RESULT_openmm_rerun_fixed_coordinates.md`, which found (on 7CIR's own
backbone only) that removing the native P4 phosphate costs ~570 kcal/mol of interface
favourability, entirely through Coulomb. Two open questions that single backbone/single leg
couldn't answer: does that number replicate on a *different* backbone, and what does P6 -- so far
only characterised geometrically (`RESULT_p6_clash_mechanism.md`) -- contribute energetically on
its own? Residue identity confirmed directly from the processed structures, not assumed: resnum
379 (peptide position P4) and 381 (P6) are SER/SER on 7CIQ (fully unmodified), SEP/SER on 7CIR
(P4 only), SEP/SEP on 7DYN (both).

## Method: the reverse leg, on 7CIQ's own fully unmodified backbone

Same protocol as the 7CIR result (36-, here 24-, paired side-chain resamples per leg, same seed
across legs so draws are paired by index, same AMBER ff14SB + phosaa14SB + GBSA OBC2 implicit
solvent), run on 7CIQ's own true crystal backbone instead: native (SER4, SER6, no SEP anywhere)
vs the same backbone with a phosphate grafted onto each site independently via
`--phosphorylate`'s local-frame transplant. n=24 rather than 36, to fit three legs (native +
two phosphorylate comparisons) inside the `development` QOS's confirmed 2-hour hard cap
(`sacctmgr show qos qdevelopment`: MaxWall=02:00:00) -- a disclosed power trade, not a cherry-pick;
the original 7CIR result's effect size (t=-5.6 at n=36) had enough headroom that n=24 was not
expected to blur a real effect, and did not.

**This is the first real end-to-end use of `--phosphorylate`.** Its local-frame geometry
(`DONOR_LOCAL_PHOS_NM`) had only been self-consistency-checked by re-applying it to 7CIR's own
frame (round-trips to <1e-4 A) -- a geometry check, not a run through OpenMM on a different
target. Flagged here, not hidden, because of what it means for one result below.

## Results, paired by draw

| leg | mean_total (kcal/mol) | se | n_ok |
|---|---|---|---|
| 7ciq native (SER4, SER6) | -3554.85 | 137.49 | 24/24 |
| 7ciq + phosphorylate 379 (P4) | -4796.64 | 127.58 | 24/24 |
| 7ciq + phosphorylate 381 (P6) | -4043.96 | 143.03 | 24/24 |

Paired (by resample draw index, same 24 rotations in every leg), decomposed by term:

| comparison | term | diff (phospho - native) | paired t | p |
|---|---|---|---|---|
| P4 (phosphorylate 379) | LJ | -1.39 | -1.11 | 0.280 (ns) |
| P4 (phosphorylate 379) | Coulomb | -1240.40 | -7.34 | 1.82e-07 |
| P4 (phosphorylate 379) | **total** | **-1241.79** | -7.32 | **1.89e-07** |
| P6 (phosphorylate 381) | LJ | -10.32 | -6.50 | **1.24e-06** |
| P6 (phosphorylate 381) | Coulomb | -478.79 | -2.81 | 9.83e-03 |
| P6 (phosphorylate 381) | **total** | **-489.11** | -2.88 | **8.48e-03** |

## What replicates, what's new, and what doesn't line up yet

**P4's effect is real on a second, independent backbone, and still entirely electrostatic** (LJ
p=0.28, not significant; Coulomb carries the whole effect, same qualitative pattern as 7CIR).
That direction and mechanism replicate cleanly.

**The magnitude does not replicate: -1241.79 kcal/mol here vs -570.28 kcal/mol removing the same
site's native phosphate on 7CIR** -- about 2.2x bigger. Three honest candidate explanations,
not adjudicated here: (a) a genuine backbone-dependent electrostatic environment (7CIQ's own
conformation puts the grafted phosphate somewhere more favourably positioned than 7CIR's native
one), (b) an artifact of the graft itself -- this is the *first* real use of `--phosphorylate`,
flagged above, and a geometric quirk in how the transplanted phosphate sits (even though
`n_ok=24/24`, i.e. nothing failed to converge) could inflate the apparent gain, or (c) adding a
phosphate and removing one are not actually mirror-image operations in this scoring scheme for
a reason not yet identified. **No theory should be built on the exact magnitude here until this
is resolved** -- the qualitative finding (real, electrostatic, P4 > P6) is on firmer ground than
the specific numbers.

**P6 gives a real, significant effect for the first time (-489.11 kcal/mol, p=0.0085)** --
smaller than P4's own effect on this same backbone (1242 vs 489, roughly 2.5x), giving a first
site-specific ranking: P4's phosphate buys more interface favourability than P6's, at least on
this backbone. This directly complements `RESULT_p6_clash_mechanism.md`'s purely geometric
account (P6 has to move ~6.8 A to avoid clashing with the groove floor) with an energetic one:
P6 is energetically favourable too, just less so than P4, not merely "tolerated despite a clash."

**P6's LJ term is also significant (-10.32 kcal/mol, p=1.24e-06), unlike P4's (null).** Small in
absolute terms next to the Coulomb effect, but a real, non-chance shift in van der Waals packing
that P4 does not show. This does not obviously fit "P6 clashes" (a clash would show up as *more*
repulsive LJ, not more favourable) -- flagged as a genuine, unexplained observation, not
theorized about further here, consistent with this project's standing caution against building
an account on a single new number.

## Still open

The 7DYN leg (both sites natively phosphorylated: does each site's contribution hold, grow, or
shrink with the other already phosphorylated?) is running separately
(`scripts/ls6_openmm_7dyn_sites.slurm`) -- its first attempt (job 3720264) crashed on every leg,
including the plain native baseline, with a `ZeroDivisionError` inside OpenMM's own
`Modeller.addHydrogens`. Root-caused by direct frame inspection, not guessed: an exact
`Vec3(0,0,0)` placement-delta coincidence at beta-2m's own N-terminal amine, specific to 7dyn's
real deposited coordinates and **unrelated to phosphorylation or to having two SEP residues** --
both of 7dyn's SEP residues matched their phosphoserine template with zero missing hydrogens.
Fixed with a tiny (1e-5 nm), fixed-seed coordinate jitter in `run_one_backbone`, confirmed to
resolve the crash interactively before being committed; negligible next to this project's own
restraint stiffness or OpenMM's coordinate roundoff, and irrelevant to the 7CIR/7CIQ numbers
above (neither hit this coincidence). Resubmitted as job 3720504; results to follow in an update
to this report. Separately, both new SLURM drivers were fixed to stop and fail loudly on a leg's
non-zero exit rather than print a clean "done" regardless (the first 7dyn attempt did exactly
that -- exited 0 despite three crashed legs).
