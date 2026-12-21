# PREREG: is the near-7CIR tail a genuine mode, or scatter from a wide ensemble?

2026-12-21. Written before any pairwise distance in this analysis is computed.
Executes against the 200 samples already on disk from jobs 3684866-3684869
(the basin run, `PREREG_7cir_basin_at_n200.md`) — no new sampling, CPU only.

## The question

`RESULT_the_basin_is_reachable_the_failure_is_selection.md` reports 31/200
B1-assigned samples and a best-of-200 of 0.824 Å, and reads this as "the right
basin is entered, rarely." That inference needs the near-7CIR samples to be
*near each other*, not just independently scattered draws that each happen to
land closer to 7CIR than to 7DYN from different directions. This checks that.

## Frame, exactly

`scripts/score_state_contrast.py` convention, reused via its own `Rec`,
`groove_map`, `peptide_map`, `kabsch` — not reimplemented: shared groove CA
(≥120 of 180, `MIN_GROOVE`), reference = 7CIR's own truth groove, every sample
(from either record) mapped into that ONE common frame via its own groove fit.
Peptide: all residues `peptide_map` resolves — 10 for this pair, not 9; the
modified residue's Cα is included (`pep_rmsd_all` convention, not `pep_rmsd`).
Once every sample's peptide Cα sits in that common frame, no further per-pair
fit is applied: pairwise sample-to-sample RMSD is computed directly on the
already-co-registered coordinates. This is a deliberate choice, stated before
computing anything — it reuses the one frame construction already audited for
this project (`cross_error_matrix.matrix`'s own docstring: "ONE frame
construction in the project") rather than inventing a second, pairwise-fit
convention that could silently disagree with it.

## Groups, fixed before computing the matrix

From the stored block data (`AA` = rmsd to 7CIR's truth, as `basin_at_n200.py`
already computes and reports):

- **G_near9**: the samples with `AA < 1.50`. The basin result already reports
  this count as 9/200; if the recount here disagrees, that is itself a finding
  and is reported before anything else.
- **G_b1 (31)**: `AA < AB` (the primary B1 criterion), already reported as
  31/200.
- **G_intact (51)** / **G_broken (149)**: the B0 covalent gate, `check_chem_validity.py`,
  exactly as `basin_at_n200.py --no-chem` omitted and the default run applies it.

## Test statistic and null, fixed before computing

For a group of size *k*: the mean of the upper-triangle (i<j) pairwise peptide
Cα RMSD within the group, k(k-1)/2 pairs.

**Null**: 1000 random size-*k* subsets drawn without replacement from all 200
samples, `numpy.random.default_rng(0)`, same statistic computed on each draw.

## Decision rule, fixed before computing

One-sided (the hypothesis under test is tighter-than-random clustering, not
looser):

- Observed statistic at or below the **5th percentile** of its null → **genuine
  mode**: the near-7CIR samples cluster, and "the basin is reachable" survives.
- Observed statistic at or above the **50th percentile** → **scatter**: the
  near-7CIR tail is independent draws that happen to land near 7CIR from
  different directions, and the collapse-to-a-single-reachable-mode reading
  does not survive.
- Between the two → reported as ambiguous, not rounded to either side.

The same three bins apply to `G_intact`/`G_broken`, read only as "does chemical
validity itself predict a tighter cluster," a separate question from the main
one.

## Standing flag, independent of what this analysis finds

The single best sample (0.824 Å, already reported with a 1.29 Å non-bonded
clash per the report's own amendment) is not entered into any mean, rate, or
"best of" figure in this analysis without its contact geometry stated beside
it. This applies to every future report that cites that sample, not only this
one.

## Reproduce

```
python3 scripts/analysis/cluster_near7cir.py \
  --arms capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261217,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261218,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261219
```
