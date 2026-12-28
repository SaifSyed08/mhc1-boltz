# CORRECTION: every OpenMM result in this project used scrambled beta-2m/peptide coordinates

2026-12-24. An independent audit (spawned to debug a separate symptom: the
minimized-RMSD-to-truth test in `openmm_minimized_rmsd_test.py` showing the
peptide moving ~5.5-6.5 A away from truth even on the TRUE crystal structure
under a groove backbone restraint) found a severe, confirmed bug in
`build_positions_and_topology()` (`scripts/analysis/openmm_energy_scan.py`,
duplicated inline in `scripts/analysis/openmm_minimize.py`), used by every
OpenMM script in this project.

## The bug

"Extra" atoms -- SEP's 4 geometrically-placed hydrogens, and each chain's OXT
-- were inserted into the OpenMM `Topology` at the correct position (required,
since residue atoms must be contiguous), but their *coordinates* were
collected into a separate `extra_coords` list and appended to the END of the
position array via `np.vstack`. From the first extra-atom insertion onward
-- as early as the groove (heavy chain)'s own C-terminal OXT -- every later
topology atom index read a position row belonging to a different atom several
slots away. Essentially the ENTIRE beta-2-microglobulin chain and the ENTIRE
peptide chain started every minimization in this pipeline from scrambled
initial coordinates.

Hard evidence (record 7cir, true crystal structure): before the fix,
`HarmonicBondForce` energy pre-minimization was +4.79e7 kJ/mol, with 559/6295
bonds more than 0.5 A from their ideal length -- some by 30-55 A (e.g. the
groove's own C-OXT bond at 51.95 A, beta-2m's C-OXT at 36.1 A). After the fix
(one position list, appended at the exact call site of each `top.addAtom()`,
same order, no side list/vstack): zero bonds off by >0.5 A, starting energy a
sane -13,035 kcal/mol.

## What this invalidates

Every OpenMM energy number this project has reported used this function (or
its inline duplicate), so every one of them reflects minimization starting
from scrambled beta-2m/peptide coordinates, not the real predicted structure:

- `RESULT_openmm_energy_vs_rmsd.md` (2026-12-21) -- the original "no
  correlation" finding between post-minimization energy and peptide RMSD.
  **RETRACTED pending a rerun with the fix.** Whether a real correlation
  exists is now unknown, not negative.
- The n=800-sample free/restrained x 7cir/7dyn x 4-block deep-scan dataset
  built 2026-12-23 (`runs/eval_val99/openmm_deep_*.json` on LS6, never written
  up as its own RESULT file). Same status: invalid, needs rerunning.
- `openmm_minimized_rmsd_test.py`'s own n=10 run this session
  (`minrmsd_restrained_solv_7cir_block16.json`) was run on the UNFIXED
  pipeline too, so its "0/10 improved" numbers are also suspect and need
  rerunning, though the crystal-truth control that exposed the bug (run
  AFTER partial debugging) suggests the qualitative "peptide drifts under
  minimization" finding may survive -- unconfirmed until rerun.

## What does NOT need retraction

The downstream symptom that triggered the audit -- the true crystal
structure's own peptide still drifting ~6.5 A from itself after minimization,
even on CORRECTLY aligned coordinates -- persists after the fix. Electrostatics
and implicit-solvent specifics were ruled out as the cause (zeroing charges,
removing solvent, both left the drift essentially unchanged). Leading
hypothesis, unproven: a real limitation of implicit/vacuum minimization on a
short, solvent-exposed peptide (no bridging waters/ion screening), not a
further code bug. See the audit's own report for the proposed follow-up tests
(cross-record generalization, a charge-sum sanity check from a compute node,
and an explicit-solvent TIP3P+ions gold-standard control).

## Fix status

Fixed on LS6 in `scripts/analysis/openmm_energy_scan.py` and
`scripts/analysis/openmm_minimize.py`, with inline comments at the fix site
("BUGFIX (2026-12-24)"). Original buggy versions preserved alongside as
`*.orig_before_posbug_fix`. **Confirmed present in the local clone's working
tree as of 2026-12-27** (independent audit re-verified both call sites append
coordinates at each `top.addAtom()` call, no leftover extra_coords/vstack
pattern) -- still uncommitted, not yet pushed.

**Update 2026-12-28: committed, pushed, and the two invalidated analyses are
rerun.** The fix landed in `8a68083` (2026-12-27). A fourth invalidated
artifact was found while checking this report against reality:
`openmm_interface_score.py` (built the same day the bug was fixed) ran twice
on 2026-12-24 -- jobs 3712082 and 3712085 -- and file timestamps prove both
runs happened on the UNFIXED code (`.orig_before_posbug_fix` is stamped Dec
24 18:22; the fix wasn't in the live files until Dec 27 15:35; the
interface-score jobs ran 19:38-20:31 the same evening as the backup, three
days before the fix). Neither run was ever written up or sent, so nothing to
retract there, but no valid prior number either.

Both the energy-vs-RMSD correlation and a real interface-score comparison
have now been rerun on the fixed code: `RESULT_openmm_rerun_fixed_coordinates.md`.
Headline: the energy-vs-RMSD null correlation is reconfirmed (though the
underlying numbers moved substantially, including a sign flip on 7dyn -- read
that as the bug mattering, not as vindication of the old numbers), and a new,
clean, paired, statistically significant result exists for the first time:
on 7CIR's own backbone, removing the phosphate costs ~570 kcal/mol of
interface favourability, entirely through the Coulomb term (LJ is
unaffected, p=0.79). This CORRECTION's downstream-symptom section (true
crystal structure still drifting under minimization) is untouched by this
update and remains open.
