# OpenMM post-minimization energy vs RMSD-to-truth: does it help pick better conformations?

2026-12-21. Answers Saif's direct question: does OpenMM energy (after a short
AMBER ff14SB + phosaa14SB minimization) correlate with peptide RMSD-to-truth, well
enough to use as a selection signal? Tested on the same `conf_real_20261216` 50-sample
pools used in `RESULT_confidence_head_real_checkpoint.md` (7CIR and 7DYN, seed
20261216), so energy and RMSD come from the exact same samples.

## Pipeline

`scripts/analysis/openmm_minimize.py` (built and validated this session: fixed a
protein-force-field-file mismatch, missing C-terminal OXT, and missing SEP hydrogens --
see that file's own history) was refactored into a batch scanner
(`scripts/analysis/openmm_energy_scan.py`) that rebuilds topology + positions fresh per
sample, reusing the `ForceField` object. Run on LS6's `development` (CPU-only)
partition via `scripts/ls6_openmm_energy_scan.slurm` -- no GPU allocation spent.
Sanity-tested at n=2 per record (job 3701343, ~10s/sample, both records produced sane
numbers) before committing to the full n=50 batch (job 3701444, 18m23s, exit 0:0).

## Some minimizations fail outright -- flagged, not silently included

3/50 samples per record did not converge to a sane minimum: `e_after` stayed positive,
or (one case per record) only dropped to a value still ~16-17 million kcal/mol below
its already-astronomical `e_before` -- clearly a local minimum the minimizer got stuck
in on a badly clashing starting geometry, not a real low-energy structure. Flagged by
`e_after > 0` or `|e_after - median| > 50*MAD`:

- **7CIR**: samples #9 (e_after=4.1M), #24 (e_after=4.3k, still 4 orders of magnitude
  above the rest), #36 (e_after=14.4M). **#36 is the oracle-best sample by RMSD
  (1.487 Å)** -- the one case where this matters most, minimization failed on exactly
  the structure we'd most want to score well.
- **7DYN**: samples #14 (e_after=16.8M), #32 (e_after=16.6M), #43 (e_after=1.28M).

The other 47/50 per record converged to a tight, sane band (roughly -8k to -13k
kcal/mol for both records) regardless of starting RMSD -- i.e. the minimizer resolves
clashes fine on most samples, it's a minority that get stuck.

## Correlation: no signal, either way

Spearman(e_after, pep_rmsd), full pool and with the 3 flagged failures per record
excluded:

| record | n (all) | rho (all) | p (all) | n (good) | rho (good) | p (good) |
|---|---|---|---|---|---|---|
| 7CIR | 50 | +0.138 | 0.34 | 47 | +0.168 | 0.26 |
| 7DYN | 50 | -0.145 | 0.32 | 47 | -0.074 | 0.62 |

Both not significant at either n, and the sign isn't even consistent between records
(7CIR trends the wrong way -- lower energy slightly associated with *higher* RMSD;
7DYN trends the right way but weakly). This is a flat, uninformative relationship, not
a noisy-but-real one.

## Top-1 pick by lowest e_after vs its actual RMSD rank

(computed over the 47 good samples per record, since a failed minimization's `e_after`
is meaningless and picking one would be a bug in the method, not a result)

- **7CIR**: lowest-`e_after` sample is #16 (e_after=-12757.7), pep_rmsd=2.767 Å --
  **rank 43/50** in the full pool by RMSD. Near the worst in the pool. Oracle-best
  (sample #36, rmsd=1.487 Å) is one of the 3 samples minimization failed on.
- **7DYN**: lowest-`e_after` sample is #8 (e_after=-12767.6), pep_rmsd=0.690 Å --
  **rank 19/50**. Middling, not close to oracle-best (sample #16, rmsd=0.317 Å).

Neither pick is useful. For 7CIR specifically, the method's single worst failure mode
(a minimization getting stuck) happened to hit the one sample that mattered.

## Bottom line

**OpenMM post-minimization energy does not track peptide RMSD-to-truth in either
record, and does not pick a good conformation.** The correlation is flat and
inconsistent in sign across the two records, and even ignoring that, the top-1 pick by
energy is mediocre-to-bad in both cases (rank 43/50 and 19/50). A short, single-pass
AMBER minimization evidently resolves local steric strain well enough to converge most
samples to a similar energy band regardless of how close the peptide backbone is to the
true bound conformation -- it isn't sensitive to the large-scale conformational
difference that matters here. This does not rule out a more careful protocol (e.g.
restrained minimization, longer MD, or an energy term more specific to the groove
contacts) finding a real signal, but the simple approach tested here -- which is what
was asked -- does not help.

Raw data: `runs/eval_val99/conf_real_20261216/openmm_energy_{7cir,7dyn}.json`
(e_before/e_after/seconds per sample), joined against `pep_rmsd` from
`val_peptide_rank*.jsonl` by sample index for the same record_id.

## Addendum: can energy at least flag bad (chemically broken) samples, separate from RMSD?

Asked directly: not reliably, and `scripts/check_chem_validity.py`'s existing bond-length
check already gives this for free, instantly, with no OpenMM run needed. Checked whether
OpenMM energy tracks the peptide backbone C(i)-N(i+1) bond-length defect that check uses
(1.20-1.45 A; `scratch_check_conf*`'s same criterion from the confidence report: 14/50
intact for 7CIR, 1/50 for 7DYN), computed directly on each raw (pre-minimization) sample:

- **`e_before` (raw clash energy) vs max backbone-bond deviation**: Spearman rho=0.276,
  p=0.052 for 7CIR (borderline); rho=0.366, p=0.009 for 7DYN (significant, but with only
  1/50 intact there's little dynamic range to test against). A real but modest signal --
  worse chemistry trends toward higher raw energy, as expected, but not strongly.
- **`e_after` (post-minimization) vs the same defect, good-minimization samples only**:
  rho=-0.095 (7CIR), rho=+0.041 (7DYN) -- both flat. **Minimization erases the signal**:
  OpenMM's own minimizer resolves/launders the broken bond toward force-field equilibrium,
  so the thing that would flag a bad sample is gone by the time you look at `e_after`.
- **Minimization non-convergence (the 3 flagged samples/record) as a chemistry flag**: no.
  For 7CIR, 2 of the 3 non-converging samples were actually chemically *intact* by the
  bond-length check -- non-convergence is catching some other severe clash, not
  specifically the backbone defect. For 7DYN all 3 happened to be broken, but so was
  47/50 of the whole pool, so that's uninformative.

**Bottom line on this angle**: `e_before` carries a weak, partially-significant echo of
gross chemical breakage, but `check_chem_validity.py`'s direct bond-length check already
tells you this exactly, instantly, and for free, with no simulation needed -- OpenMM adds
nothing a much cheaper check doesn't already give. Minimization itself actively destroys
whatever signal was there. Not useful as a bad-sample filter either.
