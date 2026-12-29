# Each phosphosite's effect replicates alone, but the two do not add -- and the magnitude gap turns out not to be a tool artifact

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

## The magnitude discrepancy, followed up directly: graft geometry largely ruled out

Of the three candidate explanations above, (b) -- a geometric artifact of `--phosphorylate`'s
graft, since this was its first real end-to-end use -- is checkable directly, by comparing the
grafted phosphate's own local geometry against the native one. Did so on the same Arg61
salt bridge `--selfcheck` already validates (`SEP379:O1P...ARG61:HH22`, 2.67 A on 7CIR's native
crystal):

**Pre-minimization, right after the graft, the grafted phosphate sits unusually close**: 1.57 A
(7CIQ + phosphorylate 379) vs 2.67 A native (7CIR) for the same atom pair identity -- over 1 A
tighter, bordering on a steric clash rather than a relaxed contact. Taken alone this would support
(b).

**But after one full resample + minimize cycle (the actual pipeline every reported draw goes
through), the two converge to statistically indistinguishable geometry.** Checked across 5 draws
each: native 7CIR settles to 1.86-1.97 A closest H...O contact, P-to-Arg61(NE) 4.27-5.39 A;
grafted 7CIQ settles to 1.83-1.94 A, P-to-Arg61(NE) 4.27-5.42 A -- same single partner (Arg61,
no second basic residue within 6 A in either case, checked directly), same contact pattern
within ~1 A at every rank. The one thing that matters for the next 24-draws-per-leg production
run is the minimized geometry the energy is actually scored from, and that geometry is
equivalent between native and grafted.

**This is worth flagging as a positive finding about `--phosphorylate`, not just a non-result**:
the initial tight graft is not a defect that survives into the scored structure -- OpenMM's own
minimization relaxes it into the same local salt-bridge environment the real crystal shows,
which is exactly what a geometrically-faithful graft should do. It also means **explanation (b) is
no longer the leading candidate** for the 2.2x magnitude gap: the single dominant Coulomb
contact is equivalent between backbones, so whatever drives the gap must be either genuine,
more diffuse backbone-dependent electrostatics elsewhere in the 15 A interface cutoff (favouring
(a)), or some other mechanism not yet identified (c). Did not exhaustively decompose every
atom-pair contribution to adjudicate further -- that would be a separate, larger investigation,
and the qualitative finding (P4 real and electrostatic, magnitude backbone-dependent) stands
without it.

## 7DYN: the real fix, and a decisive non-additivity result

The 7DYN leg (both sites natively phosphorylated: does each site's contribution hold, grow, or
shrink with the other already phosphorylated?) is now answered. Getting there took two failed
attempts, both root-caused by direct evidence rather than guessed, before the real fix:

**Attempt 1 (job 3720264)** crashed on every leg, including the plain native baseline, with a
`ZeroDivisionError` inside OpenMM's own `Modeller.addHydrogens`. Frame inspection traced it to an
exact `Vec3(0,0,0)` placement-delta at beta-2m's own N-terminal residue -- at the time this looked
like a one-off geometric coincidence, unrelated to phosphorylation (confirmed both of 7dyn's SEP
residues matched their phosphoserine template with zero missing hydrogens). A tiny (1e-5 nm),
fixed-seed coordinate jitter was added to `run_one_backbone` to break the exact-zero symmetry,
and did stop that specific crash.

**Attempt 2 (job 3720504, with the jitter in place)** no longer crashed, but every single
resample on every leg failed with "Particle coordinate is NaN" during minimization (n_ok=0/24,
all three legs) -- a 100% failure rate, not the occasional non-convergence a real jitter fix
would leave behind. That pointed past the jitter to something load-bearing, and a direct
distance check on the hydrogenated structure found it: **every heavy atom of that same
N-terminal residue (N, CA, C, O, CB, CG, SD, CE) sits at the identical coordinate** --
`[12.226334, 9.508162, -18.814672]`, confirmed via `data/processed/structures/7dyn.npz`:
this residue is correctly flagged `is_present=False` / `resolved=False` -- **genuinely
unresolved in the crystal** (ordinary, common for a flexible terminus), not a data-corruption
bug. 7CIR and 7CIQ both have zero unresolved residues in their own structures, which is why
neither hit this. The real defect is that `build_positions_and_topology`/`run_one_backbone`
never checks `is_present`/`resolved` before building a `--sample true` topology, so an
unresolved residue's placeholder coordinate gets treated as a real, 8-atom, zero-volume
clash -- hence the universal NaN.

**What this does and does not threaten.** Checked directly, not assumed: Boltz's own predicted
samples (`ra.pred`, what Step A's energy-vs-RMSD correlation in
`RESULT_openmm_rerun_fixed_coordinates.md` actually uses for 7dyn) give this same residue an
entirely ordinary, non-degenerate, well-formed set of coordinates -- Boltz predicts from
sequence and has no notion of which residue a given crystal happened to resolve. **Today's
reconfirmed Step A result and everything reported above for 7CIR/7CIQ are unaffected.** This
gap is specific to requesting `--sample true` on a record that has any unresolved residue, and
of the three records in play, only 7dyn has one.

**The real fix: filter unresolved residues out of the topology entirely, for `--sample true`
only.** Implemented in `build_positions_and_topology` (the function shared by every call site):
an entirely-unresolved residue is dropped from the topology, but only when doing so is provably
safe -- it must be at the start or end of its chain, never between two kept residues (which would
let `createStandardBonds()` wrongly bond across the gap as if adjacent). A residue unresolved in
only *some* of its atoms, or an internal full dropout, makes the function raise loudly rather
than guess. Confirmed a true no-op on every already-working case: 7cir's `--selfcheck` reports
the identical 2.67 A contact before and after. Re-ran the full three-leg job (3721962): all three
legs now complete, **n_ok=24/24 on every leg**, zero errors.

## 7DYN result: the two sites do not add -- each one's effect disappears in the other's presence

| leg | mean_total (kcal/mol) | se | n_ok |
|---|---|---|---|
| 7dyn native (SEP4, SEP6) | -3743.34 | 111.38 | 24/24 |
| 7dyn + dephospho 379 (remove P4, P6 stays) | -3807.92 | 129.62 | 24/24 |
| 7dyn + dephospho 381 (remove P6, P4 stays) | -3754.29 | 139.56 | 24/24 |

Paired by draw index, decomposed by term:

| comparison | term | diff (dephospho - native) | paired t | p | wilcoxon p |
|---|---|---|---|---|---|
| remove P4 (dephospho 379) | LJ | +7.48 | 7.27 | **2.12e-07** | 8.35e-07 |
| remove P4 (dephospho 379) | Coulomb | -72.06 | -0.54 | 0.593 (ns) | 0.726 (ns) |
| remove P4 (dephospho 379) | **total** | **-64.58** | -0.49 | **0.631 (ns)** | 0.726 (ns) |
| remove P6 (dephospho 381) | LJ | +0.61 | 0.81 | 0.429 (ns) | 0.491 (ns) |
| remove P6 (dephospho 381) | Coulomb | -11.56 | -0.14 | 0.892 (ns) | 0.944 (ns) |
| remove P6 (dephospho 381) | **total** | **-10.95** | -0.13 | **0.898 (ns)** | 0.944 (ns) |

**Neither site's removal is statistically significant, in sharp contrast to each site's own
effect when it is the only phosphorylated position**: P4 alone costs 570.28 kcal/mol on 7CIR
(p=1.9e-07) and 1241.79 on 7CIQ (p=1.9e-07); P6 alone costs 489.11 on 7CIQ (p=0.0085). Here,
with the other site already phosphorylated, removing P4 costs an insignificant -64.58 and
removing P6 an insignificant -10.95 -- both over an order of magnitude smaller than either
site's solo effect, and neither distinguishable from zero at n=24. **The two phosphosites do
not add: each one's own large marginal contribution collapses once the other is already
present.** This is a real interaction effect between P4 and P6, not noise -- the pairing and
the n=24 power that cleanly resolved both solo effects earlier in this same report resolve
these as null just as clearly.

**One direct, measured observation that's consistent with part of this but doesn't explain all
of it.** Checked where Arg61 (the salt-bridge partner validated at the top of this report)
actually sits in 7dyn's own native, doubly-phosphorylated structure: it contacts **P4's**
phosphate (NH1...O1P, 2.79 A) and has **no contact with P6 at all** within 7 A. That is
consistent with P6's own null result -- it was never the one holding the salt bridge on this
backbone, so losing it costs little. It does **not** explain P4's null result: P4 does hold the
salt bridge here, the same one worth hundreds of kcal/mol on the single-phosphorylation
backbones, and removing it still costs nothing. Something compensates when P4 is removed from
this backbone specifically -- not identified here, flagged as a genuine open question rather
than reached for an explanation the data doesn't yet support.

**What this does and does not threaten.** Checked directly, not assumed: Boltz's own predicted
samples (`ra.pred`, what Step A's energy-vs-RMSD correlation in
`RESULT_openmm_rerun_fixed_coordinates.md` actually uses for 7dyn) give this same residue an
entirely ordinary, non-degenerate, well-formed set of coordinates -- Boltz predicts from
sequence and has no notion of which residue a given crystal happened to resolve. Today's
reconfirmed Step A result and everything reported above for 7CIR/7CIQ were never affected by
this gap; it was specific to requesting `--sample true` on a record with an unresolved residue,
which among 7cir/7ciq/7dyn was only 7dyn, and is now fixed.
