# The irreducible floor: how much of "model error" is the crystals disagreeing

Run 2026-12-08, `scripts/deposited_floor.py`, over all 1084 processed structures.
Free -- no GPU, no SU. Groove frame throughout: MHC heavy-chain CA superposed,
peptides compared where they sit.

> **This report was substantially wrong in its first version and the headline is
> withdrawn. See §5.** An independent audit found a category error (a mean
> compared against a median), a wrong denominator, and a model median taken from
> a different record set. The corrected result is weaker and still worth having.

## The question

Every effect size in this project is 0.03-0.26 A, read against a model top-1
median of 0.62-1.14 A. Nobody has asked what the achievable minimum is.

Boltz-1 emits one conformation per input. So wherever the record set contains the
**same peptide in the same groove** more than once and those deposits disagree, a
single-conformation predictor must be wrong about at least one of them.

## Method

Group all 1084 records by peptide sequence, normalising modified residues to
their parent (SEP->SER, TPO->THR, PTR->TYR, OSE->SER, E7P->SER). For each family
of >=2, compute pairwise groove-frame peptide CA RMSD. The floor is the mean
error, over the whole family, of the best single conformation:

```
floor = min over candidate p of  (1/n) * sum over ALL members o of d(p, o)
```

restricted to candidates that are themselves deposits.

**Two things that makes it:** an upper bound (the true optimum need not be a
deposit), and a statement about the family's **mean** error -- not a per-record
bound. Both matter in §5.

Then split families by whether the model could tell the records apart. A family
differing in the groove gives the model distinguishing information, so its spread
is not a floor; predicting one conformation there is a real failure. Only
families whose heavy chain is sequence-identical over the groove (first 180 aa)
have effectively identical input.

178 families, 532 records, 1083 of 1084 structures usable.

## Result

| | families | records | val records | median family floor | val-weighted mean |
|---|---|---|---|---|---|
| **same groove** (input identical) | 83 | 207 | **26** | 0.337 A | **0.450 A** |
| different groove (model has distinguishing input) | 95 | 323 | 20 | 0.477 A | 0.486 A |

Record-weighted mean over all 530 comparable records: 0.536 A.

## The honest comparison

Floor and model must be compared **mean against mean, on the same records.** On
the 26 same-groove validation records:

| quantity | value |
|---|---|
| corrected floor, mean over the 26 | **0.450 A** |
| best arms, top-1 **mean** over the same 26 | **0.729 - 0.807 A** |
| pretrained (query-only), mean over the same 26 | 1.130 A |

So roughly **0.45 of the ~0.80 A mean error on these records is irreducible** --
about **56%** -- and the model sits about **0.35 A above** the floor. That is the
claim this analysis supports.

Sanity: RRFSRSPIRR reproduces at 1.87/2.26/2.55 A pairwise, matching the 2.55 A
figure in `RESULT_basin_collapse.md`. Note this is **not** independent validation:
`basin_collapse.py` uses the same groove-frame method on the same npz files, so it
is two implementations of one calculation agreeing.

## 5. What was wrong in the first version

The first version claimed "floor 0.655 A versus a best-checkpoint median of
0.656 A, so the model is already at the floor." **Every part of that is wrong.**

1. **A mean compared against a median.** 0.655 was the *mean* of per-record
   floors; the median was 0.457. 0.656 was called a median.
2. **The 0.656 came from a different record set** -- a global/seen-allele median
   in `RESULT_dataset_structure.md`, not the model's value on these 26 records.
   On the 26, the best arm's top-1 median is 0.605 and its mean 0.807.
3. **The denominator was wrong.** The old figure used the 1-medoid *cost*,
   `(1/(n-1)) * sum over o!=p`, which excludes the zero self-distance. The mean
   error of a single conformation divides by **n**. That overstates the floor by
   `n/(n-1)` -- exactly **2x for the 58 of 83 same-groove families with n=2**,
   where two deposits d apart admit a prediction averaging d/2, not d. Correcting
   it moves the same-groove validation figure from 0.655 to **0.450 A** and the
   median from 0.457 to 0.337.
4. **Decisively: records beat the old "floor."** Depending on the arm, **7 to 12
   of the 26 records scored below their own family floor** (e.g. 7DYN at 0.38
   against a family floor of 2.06). A bound beaten by up to 46% of the records it
   covers is not a bound. The cause is category error (2): a per-family mean
   assigned to every member is not a per-record bound, and cannot be compared
   against a median over records.

**A second bug, found in the same audit:** `load()` ignored the valid-chain mask
(`npz["mask"]`), the same 7PHR-class error already made once in this project.
225 records carry at least one masked-out protein chain and 24 had their MHC or
peptide pick changed by it. Fixing it dropped "unusable" from **18 to 1** and the
">10 A, not residue-comparable" rejections from **37 to 8** -- so three quarters
of those rejections were this bug rather than genuine conformational difference.
The corrected code is in `scripts/deposited_floor.py`.

## What this does and does not license

**Does.** "The fine-tune improves median peptide RMSD by 0.25 A" should be read
against ~0.45 A of irreducible disagreement on the records where it is
measurable, which is a little over half the achieved error. That makes a small
improvement interpretable, and it is a benchmark-level statement about the pMHC
validation set.

**Does not.**
- It covers **26 of 99** validation records. Peptides crystallised repeatedly may
  be systematically more flexible or more studied, so this is not a random subset
  and the figure should not be extended to the other 73.
- It is an **upper bound on the floor**: the optimal conformation need not be one
  of the deposits.
- It bounds a family's **mean** error, not any individual record's. Individual
  records legitimately score below it.
- Some spread is **coordinate error rather than genuine conformational
  difference**, and this run does not separate them. Resolution, real-space fit
  and B-factors would be needed.
- "Same groove" is the first 180 aa being identical; the rest of the heavy chain,
  light chain, crystal form and conditions can still differ.
- Residues are paired by index within chain, with pairs over 10 A reported rather
  than averaged in.

## Recorded so the next analysis does not repeat them

1. **Multiple complexes per asymmetric unit.** Taking the shortest protein chain
   as the peptide can pick one belonging to a different copy than the chosen
   heavy chain; superposing on the heavy chain then leaves peptides tens of
   angstroms apart (**54 A and 107 A** were produced before this was caught).
   Fixed by choosing the short chain nearest the selected heavy chain **and** by
   respecting the valid-chain mask.
2. **Check the denominator of any "floor".** Whether the self-distance is in the
   average changes a two-member family's bound by 2x.
3. **A bound that records beat is not a bound.** Run that test first; it would
   have caught this in one line.


## 6. The record set is 27% one family (added 2026-12-08, second audit)

`scripts/deposited_floor.py` reports `EPRSPSHSM 7 7 7 same 0.39`, i.e. **7 of
the 26 same-groove validation records are the EPR family**, whose own
single-conformation floor is 0.3921 A (`claim_checks.check_self_distance`
confirms the n denominator; the n-1 medoid cost would be 0.4574, and
`check_bound` reports 0 of 7 records beating it).

So the 0.450 A validation-weighted mean is **a quarter driven by one peptide
sequence in one groove**. The existing "not a random subset" caveat does not say
this and should. Two consequences:

* The floor is not a per-record bound that generalises; it is a mean over a set
  with one dominant family. Quote it with n=26 and the EPR share attached.
* **Post-cutoff repeat-deposit families are simply not in the PDB in larger
  numbers.** This set cannot be grown by looking harder. State 26 and the
  non-randomness and move on, rather than implying a larger study is pending.

Also worth recording because it cuts the other way: the clean held-out set used
for the matched-depth comparison in `RESULT_epr_family.md` §1 contains **zero**
EPR records. So the floor result and the fine-tuning result rest on
**disjoint** evidence, and neither corroborates the other.
