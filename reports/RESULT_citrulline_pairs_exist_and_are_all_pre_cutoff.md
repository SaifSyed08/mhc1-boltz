# The citrulline census: 2 families, 15 deposits, 5 modified — and every one is pre-cutoff

Date: 2026-12-15. `scripts/analysis/ptm_pair_census.py`, run over all 1,084 preprocessed
deposits. Release dates from `data/rcsb_meta.json`
(`rcsb_accession_info.initial_release_date`). CPU only.

## A defect in the first run of this census, found and fixed before reporting

The first version grouped **only records that carry a modification**, so an unmodified partner
could never appear in a group — and the script duly reported "matched pairs: none". That is the
one thing the census exists to find. Every record with a protein peptide chain is now grouped
regardless of modification, and the answer inverts completely. Recorded here because the
failure mode is generic: *a census that filters on the property it is counting cannot find the
property's complement.*

## What is actually there

Citrulline sits in the **peptide** chain in all five records (3dtx carries it on the MHC side
as well). Two parent peptides:

**RRKWRRWHL — 13 deposits**

| citrullinated | released | unmodified | released |
|---|---|---|---|
| 3b3i | 2008-07-22 | 1of2, 1ogt | 2004-01-29 |
| 3b6s | 2008-07-22 | 5def, 5deg | 2015-11-18 |
| 3dtx | 2009-05-05 | 5ib1–5ib5 | 2017-02-01 |
| 3hcv | 2009-06-09 | | |

**VLRDDLLEA — 2 deposits**

| 3ft2 (CIR) | 2009-04-28 | 3ft4 (unmodified) | 2009-04-28 |

3ft2/3ft4 is a clean 1:1 pair released the same day — the tightest matched pair in the whole
inventory, phospho included.

## The limitation that governs how this can be used

**All 15 deposits are pre-cutoff** (2004–2017, against Boltz-1's 2021-09-30). So citrulline

- **expands the trainable pair inventory** from 2 families to 4, which is what "train on more
  pairs / rotating split" needed and did not have;
- **adds nothing to the post-cutoff test set**, so it cannot test generalisation to unseen
  structures.

## But it is a falsification test of the memorisation hypothesis

`RESULT_the_predictions_collapse_onto_one_state.md` §2 noted that response tracks the training
cutoff — the one pre-cutoff pair with a resolvable crystal separation lands on the diagonal, the
post-cutoff pairs collapse — and flagged that this rests on n = 1 and is a hypothesis, not a
finding. Citrulline tests it in the direction that can kill it:

| citrulline pairs come out | consequence |
|---|---|
| **COLLAPSE** | memorisation is REFUTED as the explanation — a pre-cutoff pair collapsed |
| DIAGONAL | consistent with memorisation; still not proof, since being pre-cutoff is confounded with everything else about these deposits |

That asymmetry is the point. One outcome is decisive and the other is not, and the decisive one
is available for the cost of predictions on 15 single records.

It is also a **charge-opposite** chemistry — citrullination removes a positive charge from
arginine where phosphorylation adds negative charge — so it tests whether the collapse is about
modification in general or about phosphate in particular.

## What is NOT established here

- No prediction has been run on any citrulline record. This is an inventory, not a result.
- Whether the crystal separation **within** either citrulline family exceeds the ~0.5–0.8 Å
  prediction error floor is unmeasured. If it does not, these pairs will be as uninformative as
  7s8f/7s8a and 7s7e/7s7f, and the falsification test dies before it runs. **Measure the
  crystal differentials first; they cost nothing and they gate the GPU work.**
- 3dtx carries citrulline on the MHC chain too, so it is not a clean peptide-only contrast.
- The 9 unmodified RRKWRRWHL deposits span 2004–2017 and different studies; they are not
  matched to the citrullinated four in crystallisation conditions, which is exactly the
  confound `AUDIT_zhao_crystal_packing_and_conditions.md` found in the Zhao family. Check
  space group and lattice contacts before trusting any differential from them.

---

# Appendix: conformational diversity before and after fine-tuning

Mean pairwise peptide Cα RMSD within each arm's 50 samples, common groove frame. Paired
bootstrap over sample indices, 10,000 draws, against pretrained.

| record | arm | mean pairwise | p95 | delta vs pretrained |
|---|---|---|---|---|
| 7cir | zeroshot | 1.299 | 2.214 | — |
| 7cir | **ft** | 1.160 | 2.059 | **−0.139 [−0.295, −0.006] RESOLVED** |
| 7cir | diff | 1.304 | 2.179 | +0.005 [−0.195, +0.208] |
| 7dyn | zeroshot | 0.920 | 1.595 | — |
| 7dyn | **ft** | 0.738 | 1.231 | **−0.183 [−0.391, −0.058] RESOLVED** |
| 7dyn | diff | 0.923 | 1.474 | +0.002 [−0.160, +0.090] |

**Ordinary fine-tuning narrows the ensemble on both records; the differential loss does not.**
That is a clean separation between the two objectives and it is consistent with the earlier
burial observation that fine-tuning removed the model's uncertainty rather than correcting it.

One honest wrinkle: preserving diversity did not preserve the best sample. Best-of-50 against
the 7CIR crystal is 1.449 Å pretrained, 1.915 Å for `ft`, and still 1.677 Å for `diff` — so
`diff` keeps the spread but moves it, rather than keeping the part of it that was useful.

---

## GATE RESOLVED 2026-12-16 -- the citrulline falsification test is dead

The differential measurement this report asked for has been made:
`reports/RESULT_identical_inputs_two_conformations_pvipr.md`,
`scripts/analysis/pvipr_polymorphism.py`.

- **3ft2 / 3ft4** (the same-day matched pair): peptide Cα differential **0.246 Å**,
  below the 0.5-0.8 Å error floor. Uninformative, exactly as feared.
- **RRKWRRWHL**: contains a 1.5-1.8 Å differential, but it does **not** track
  citrullination -- both states occur in modified and in unmodified deposits.

**Do not spend GPU time on citrulline as a test of generality.** It cannot
distinguish the hypotheses.

The census did, however, turn up something better from the same 15 files: a
pre-cutoff, lattice-clean, sequence-identical two-conformation benchmark with
13 deposits. See the report above.
