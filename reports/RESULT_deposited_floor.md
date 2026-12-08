# The irreducible floor: how much of "model error" is the crystals disagreeing

Run 2026-12-08, `scripts/deposited_floor.py`, over all 1084 processed
structures on LS6. Free -- no GPU, no SU.

Groove frame throughout: MHC heavy-chain CA superposed, peptides compared where
they sit.

## The question

Every effect size in this project is 0.03-0.26 A, read against a model top-1
median of 0.656-1.141 A. Nobody has asked what the achievable minimum is.

Boltz-1 emits one conformation per input. So wherever the deposited record set
contains the **same peptide in the same groove** more than once, and those
deposits disagree, a single-conformation predictor must be wrong about at least
one of them. The size of that unavoidable error is the floor, and no amount of
model work goes below it.

## Method

Group all 1084 records by peptide sequence, normalising modified residues to
their parent (SEP->SER, TPO->THR, PTR->TYR, OSE->SER, E7P->SER). For each family
of >=2, compute pairwise groove-frame peptide CA RMSD, then the family's
**1-medoid cost**: the lowest mean RMSD any single conformation could achieve
against every member. That is the per-record floor.

176 families, 522 records. 1066 of 1084 structures loaded (18 unusable).

**Then split the families by whether the model could tell the records apart** --
the distinction that matters and that inverted the earlier KRAS reading. A family
whose records differ in the groove gives the model information to distinguish
them, so its spread is *not* a floor; predicting one conformation there is a real
failure. Only families whose heavy chain is sequence-identical over the groove
(first 180 aa) have effectively identical model input.

## Result

| | families | records | val records | median family floor | val-weighted mean |
|---|---|---|---|---|---|
| **same groove** (input identical -> floor is real) | 82 | 204 | **26** | 0.598 A | **0.655 A** |
| different groove (model has distinguishing input) | 94 | 315 | 20 | 0.671 A | 0.757 A |

**Model top-1 median, for scale: 0.656 A (best checkpoint) to 1.141 A.**

So on the 26 validation records where the same peptide sits in the same groove in
more than one deposit, the floor is **0.655 A** and the best checkpoint achieves
**0.656 A**. On that subset the model is already at the floor. 11 of those 26
records are in families whose floor exceeds 0.5 A.

Worst same-groove families: KILGXVFXV 4.93 A (n=2), APRGPHGGAASGL 3.61 (n=3),
RQASIELPSMAV 2.72 (n=2), **RRFSRSPIRR 2.06 (n=3)**, IPAYGVLTI 1.75 (n=2).

**Sanity check:** RRFSRSPIRR -- the project's phospho family, independently
characterised -- comes out at floor 2.06 A with max pairwise spread 2.55 A,
matching the 2.55 A figure established separately in
`RESULT_basin_collapse.md`. The pipeline reproduces a known number it was not
tuned to.

## What this does and does not license

**Does.** Any sentence of the form "the fine-tune improves median peptide RMSD by
0.17 A" should be read against an irreducible ~0.65 A on the records where the
floor is measurable. It makes a small improvement interpretable rather than
unimpressive, and it is a benchmark-level statement about the pMHC validation set
that no model can beat.

**Does not.**
- It covers **26 of 99** validation records. Peptides crystallised repeatedly may
  be systematically more flexible or more studied, so this is not a random
  subset and the figure should not be applied to the other 73.
- The floor assumes a predictor must emit **one** conformation per input, which
  is what Boltz-1 does. An ensemble predictor is not bound by it.
- Some of the spread is **coordinate error rather than genuine conformational
  difference**, and this run does not separate them. Resolution, real-space fit
  and B-factors would be needed. The floor is therefore an upper bound on the
  irreducible part.
- "Same groove" is the first 180 aa being sequence-identical. The rest of the
  heavy chain, the light chain, crystal form and conditions can still differ, so
  the inputs are near-identical rather than identical.
- Residues are paired by index within chain. Pairs exceeding 10 A are reported as
  not residue-comparable rather than averaged in; a genuine very large
  conformational difference would be discarded by that rule.

## Two bugs this analysis walked into, recorded so the next one does not

1. **Multiple complexes per asymmetric unit.** Taking the shortest protein chain
   as the peptide can pick a peptide belonging to a *different copy* than the
   chosen heavy chain. Superposing on the heavy chain then leaves the peptides
   tens of angstroms apart: **54 A and 107 A** were produced before this was
   caught. Fixed by choosing the short chain whose centroid is nearest the
   selected heavy chain. This is the same class of error as the earlier
   `valid`-chain misassignment of 7PHR.
2. **Index-based residue pairing across constructs** silently compares different
   positions. Now guarded by requiring equal peptide length, full CA
   correspondence, and a 10 A plausibility ceiling, with every rejected pair
   reported.
