# The OpenMM rerun with corrected coordinates: one claim reconfirmed, one new clean result

2026-12-28. Job 3719522 (CPU-only, `development` partition, no GPU-hour cost), built because
`reports/CORRECTION_openmm_position_topology_misalignment.md` retracted
`RESULT_openmm_energy_vs_rmsd.md` and, separately, because checking file timestamps on LS6
showed `openmm_interface_score.py`'s own two prior runs (jobs 3712082, 3712085, both 2026-12-24)
also predate the real fix -- the `.orig_before_posbug_fix` backups are stamped Dec 24 18:22, the
fix wasn't written into the live files until Dec 27 15:35, and those jobs ran Dec 24 19:38-20:31,
an hour after the backup and three days before the fix. Neither prior interface-score run was
ever written up or sent to Ernest, so there was nothing to retract there, but also no valid prior
number to reuse.

Pre-flight: refused to run unless both `openmm_energy_scan.py` and `openmm_minimize.py` carry
the `BUGFIX (2026-12-24)` marker (they do), then ran `openmm_interface_score.py --selfcheck` --
confirms a real crystal Arg-NE/phosphate-O salt bridge scores net favourable, the exact failure
mode `RESULT_rotamer_selection_not_conditioning.md` finding 7 already caught once in this
project's own prior hand-rolled scorer. Passed before anything else ran.

## Step A: energy-vs-RMSD correlation, reconfirmed null -- but the underlying numbers moved a lot

Same pools (`conf_real_20261216`, 7cir/7dyn, n=50), same method as the original (now-retracted)
report, fixed code.

| record | n(all) | rho_all | p_all | n(good) | rho_good | p_good | flagged |
|---|---|---|---|---|---|---|---|
| 7cir | 50 | -0.007 | 0.962 | 48 | +0.079 | 0.592 | 2 |
| 7dyn | 50 | +0.107 | 0.458 | 50 | +0.107 | 0.458 | 0 |

**Qualitative conclusion holds: no significant correlation either record, either way of counting.**
This is the claim already sent to Ernest on 2026-12-23 ("OpenMM energy didn't correlate with
structural accuracy") -- it stands, now on correct coordinates.

**But do not read this as "the bug didn't matter."** The original (scrambled-coordinate) rho
values were +0.138/+0.168 (7cir, all/good) and -0.145/-0.074 (7dyn, all/good) -- inconsistent in
SIGN between the two records. The refixed values are -0.007/+0.079 (7cir) and +0.107/+0.107
(7dyn) -- 7dyn's sign flipped outright, 7cir moved to essentially zero either way. The specific
numbers were wrong and moved by amounts comparable to the effect itself; only the broad
qualitative verdict (flat, not significant, not usable as a selection signal) happens to survive
the fix. A different question asked of this same buggy data could easily have come out the wrong
way; this one didn't, by what should be read as coincidence, not vindication of the old number.

## Step B: the real side-chain-resampling comparison Ernest asked for -- a first valid number

7CIR's own true crystal backbone, held fixed, side chains beyond CB resampled 36 times (same
seed, same 36 random rotations applied in both legs -- confirmed paired by `draw` index, not
just matched by sample count), each resample minimized with OpenMM (AMBER ff14SB + phosaa14SB,
implicit GBSA solvent), scored as interface energy (attraction + 0.55 x repulsion + real Coulomb
from the same `NonbondedForce`, Ernest's own weighting). Two legs on the identical backbone:
native (SEP intact) vs the same structure with residue 379 mutated SEP->SER (`--dephospho`,
phosphate stripped, everything else identical).

| leg | mean_total (kcal/mol) | se | n_ok |
|---|---|---|---|
| native (SEP) | -4634.76 | 96.81 | 36/36 |
| dephospho (SER) | -4064.48 | 93.16 | 36/36 |

Paired by resample draw (same 36 rotations in both legs, so this is a real paired comparison, not
two independent samples): **mean difference -570.28 kcal/mol, sd 610.69, paired t=-5.603,
p=2.58e-06; Wilcoxon signed-rank p=9.41e-06. 31 of 36 individual paired draws agree in direction.**
The native phosphorylated structure's interface is significantly more favourable than the
identical backbone without the phosphate -- a real, well-powered effect, not noise, and this is
the first number from this pipeline that has ever been trustworthy (both this project's own
prior interface-score runs and the generic energy-vs-RMSD analysis were on scrambled
coordinates until Step A/B above).

### Decomposition: entirely electrostatic, not steric -- directly answers what Ernest asked about

Each resample's energy is already recorded as `lj_score` + `coulomb` separately. Split by term,
paired:

| term | native mean | dephospho mean | diff | paired t | p |
|---|---|---|---|---|---|
| LJ (van der Waals) | -373.57 | -373.90 | **+0.33** | 0.27 | **0.789** |
| Coulomb | -4261.20 | -3690.58 | **-570.61** | -5.60 | **2.59e-06** |
| total | -4634.76 | -4064.48 | -570.28 | -5.60 | 2.58e-06 |

**The van der Waals term is completely unaffected by removing the phosphate (diff ~0, not
significant) -- the LJ packing at the groove interface does not care whether the phosphate is
there.** The entire -570 kcal/mol effect is electrostatic, and the Coulomb difference alone
(-570.61) accounts for essentially all of the total difference (-570.28). This is exactly what
Ernest's Dec 24 email suggested looking into ("electrostatic interactions and hydrogen bonding...
given the introduction of a phosphate group") and gives a clean, mechanistically legible answer:
the phosphate's contribution to interface favourability in this crystal's own conformation is a
charge effect, not a shape effect.

## Caveats, stated plainly

- **One backbone.** This is 7CIR's own true crystal structure only -- the native vs dephospho
  comparison on the SAME fixed geometry, not a comparison across different predicted poses, and
  not yet the reverse leg (7CIQ's native SER backbone with a phosphate geometrically grafted on,
  `--phosphorylate`) that would complete the thermodynamic cycle. Not run this pass.
- **Side-chain resampling only, not backbone.** Per the script's own documented scope-down, each
  interface residue's side chain beyond CB is treated as one rigid body rotated about CA-CB, not
  a full chi-rotamer tree. A coarser perturbation than Ernest's literal suggestion, built this way
  deliberately rather than block on building a full rotamer library first.
- **Interface energy, not binding free energy.** This is Ernest's own modified-LJ-plus-real-
  Coulomb interface score (attraction + 0.55 x repulsion, 6 A atom cutoff, 15 A Ca-Ca residue
  prefilter), not a rigorous MM-GBSA binding free energy with entropy terms. Useful as a relative,
  same-backbone comparison; not a quantitative binding affinity.
- **No per-residue decomposition yet.** Ernest's step 6 ("decompose the energy scores by residue")
  is not done this pass -- the per-draw data already on disk has per-atom-pair contributions
  available in principle, but extracting a clean per-residue table is separate, not-yet-built work.

## What this does and doesn't change

- Confirms (not merely repeats) the claim already in Ernest's inbox about energy-vs-RMSD
  correlation -- same conclusion, now trustworthy, with the caveat above about how much the raw
  numbers moved.
- Gives, for the first time, a real, validated, well-powered, mechanistically clean number for
  the side-chain-resampling workflow Ernest suggested on 2026-12-24: phosphorylation makes this
  crystal's own groove interface more favourable, entirely through electrostatics.
- Does not retract or touch the P4-P6 clash-guidance result or anything else already sent.
- Both prior (invalid) interface-score JSON outputs remain on disk at their original paths,
  un-deleted, for anyone who wants to see exactly how much the bug moved the numbers; the new
  outputs are suffixed `_refixed` throughout so the two are never confused.
