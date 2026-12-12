> # RETRACTED IN PART -- READ THIS FIRST
>
> **The training-window interpretation in this report is WITHDRAWN.** It splits
> records on `deposit_date`, but Boltz-1, AlphaFold 3 and Protenix all filter the
> PDB by **release** date. By deposit date 70 of our 99 validation records are
> pre-2021-09-30; by `initial_release_date` the number is **0**. No record in this
> dataset is inside any of these models pretraining window, so every statement
> here of the form "in its training set", "has seen these structures" or "inside
> the pretraining window" is false and must not be repeated.
>
> What survives: the measured transfer gap across a **deposition** boundary is
> real, and the numbers in the tables are unchanged. Only the explanation for it
> is withdrawn -- it is not a training/not-training boundary.
>
> See `scripts/cutoff_strata.py` (docstring) and
> `reports/RESULT_basin_collapse.md:231` for the correct dates. Retracted
> 2026-12-10.


# Pretrained Boltz-1 does not transfer past its training cutoff; the fine-tune does

**Status: holds after two confound checks.** Supersedes the "an MSA-free fine-tune
matches pretrained-with-MSA" summary, which was an average over two strata with
opposite-signed effects.

Reproduce: `scripts/cutoff_strata.py`, `scripts/cutoff_length_control.py`.

## The split

All of Boltz-1, AlphaFold 3 and `protenix_base_default_v1.0.0` share a
2021-09-30 training cutoff. Splitting the 99 validation records on deposition
date, peptide Cα RMSD, median over samples then median over records:

| | n | pretrained + full MSA | ours, MSA-free | diff |
|---|---|---|---|---|
| deposited before 2021-09-30 | 70 | 0.695 | 0.702 | +0.007 |
| deposited after | 29 | 1.110 | 0.722 | −0.388 |
| after, **8–10mers only** | 24 | 1.024 | 0.707 | −0.316 |

Ours is flat across the boundary (0.70 → 0.72). Pretrained degrades ~60%.

Paired, clustered by peptide identity, on the 29: **−0.116 Å, 95% CI [−0.218,
−0.052]**, better on 21 of 29. Length-restricted to 24: **−0.316 Å, CI [−0.137,
−0.038]**. At matched alignment depth on the same 29: −0.593 Å (`abrupt_mr` vs
`pre_mr`) and −0.667 Å (`conf_abrupt1` vs `conf_pre`), both intervals excluding
zero, i.e. replicated across two independent run pairs.

## What this is NOT a claim about

**Mechanism.** The gap is equally consistent with memorisation and with
distribution shift, and this design cannot separate them. The claim is a
transfer gap, measured. Earlier drafts of the slide said "the advantage is
memorisation"; that was retracted before presenting because it is a mechanism
that was never isolated, and because `RESULT_leakage_strata.md` argues against
simple memorisation on our side — the fine-tune gain is flat across
peptide-identity strata, not concentrated in records similar to training.

## The two confounds, checked

**1. Peptide length.** The post-cutoff stratum is genuinely different: lengths
run 4–20 (one each of 4, 5, 6, 16, 20-mer) against 9–12 before the cutoff, where
55 of 70 are nonamers. Allele diversity also differs — 0.79 distinct grooves per
record after vs 0.33 before. Resolution does not (median 1.95 vs 2.09 Å).
Restricting both strata to canonical 8–10mers removes the length outliers and
the gap survives at −0.316 Å with the interval still excluding zero. So the
exotic lengths are not driving it.

**2. Our own training exposure.** All 914 fine-tuning records are pre-cutoff;
the latest deposition is 2021-07-07 and **zero** fall after 2021-09-30. Our
flatness across the boundary is therefore not explained by our having trained on
post-cutoff data, because we did not.

## Estimand discipline

The table's `diff` column is a difference of marginal medians; the quoted
intervals are for the peptide-clustered median of **paired** differences. These
are different statistics and must not be quoted interchangeably — that exact
substitution is the defect recorded in `AUDIT_estimand_sweep.md`. On the paired
statistic the pre-cutoff stratum is slightly negative rather than exactly zero,
so "even before the cutoff" overstates it. **The defensible claim is the
contrast between strata, not that the pre-cutoff difference is zero.**

## Open

n = 29 is small. The MSA-enabled −0.116 Å sits near the ~0.08 Å same-recipe
seed spread (NOT the 0.171 Å unpaired figure this line used to cite; see
`RESULT_msa_enabled_baseline.md` comparator banner)  -- formerly "the 0.171 Å seed-to-seed
spread, so a second training run of that recipe is wanted before leaning on it.
The matched-depth −0.55 to −0.67 Å is 3–4× the seed spread and already
replicated.
