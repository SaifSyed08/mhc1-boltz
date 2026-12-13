# The benchmark pools recall and generalisation, and the split follows peptide family

**Status 2026-12-13: no GPU. Dates from the RCSB GraphQL API; cutoff from the
Boltz-1 paper. Not audited. Nothing sent to Ernest or Dima.**

## The claim

> **12 of the 21 phosbench records were in Boltz-1's training set. The split
> falls exactly along peptide family. The one pair that recovers its
> displacement is a training pair, and both families reported as collapsing
> worst are entirely post-cutoff.**

Boltz-1 trains on all PDB entries released **before 2021-09-30** — the same
cutoff AlphaFold3 used — with entries from 2021-09-30 to 2023-01-13 reserved for
validation and test ([Boltz-1 paper](https://gcorso.github.io/assets/boltz1.pdf),
[PMC11601547](https://pmc.ncbi.nlm.nih.gov/articles/PMC11601547)).

Initial release dates, fetched from RCSB on 2026-12-13:

| family / peptide | records | released | status |
|---|---|---|---|
| GLLGSPVRA | 3fqt, 3fqu, 3fqw, 3fqx | 2009-03-03 | **training** |
| RQASIELPSMAV | 4nny, 4nnx, 4no0, 4no2 | 2014-11-19 | **training** |
| RQASIELPSMAV | 4no5, 4no3 | 2014-12-24 | **training** |
| — | 5iek, 5ieh | 2016-12-07 | **training** |
| RRFSRSPIRR | 7ciq, 7cir, 7dyn | 2022-03-09 | post-cutoff |
| EPRSPSHSM | 7rzd, 7rzj, 7s7e, 7s7f, 7s8f, 7s8a | 2022-11-02 | post-cutoff |

**12 training, 9 post-cutoff.** No record straddles the line, and no *pair* is
mixed — every pair is cleanly one or the other, which is lucky and should not be
assumed to persist if records are added.

## Why this matters more than any single number in the project

Lay it beside the gated state-contrast results:

| pair | recovered | seen in training? |
|---|---:|---|
| **4nny/4nnx** | **50.2%** | **training** |
| 7ciq/7cir | 4.6% | post-cutoff |
| 4no0/4no2 | 3.1% | training |
| 3fqt/3fqu | −8.8% | training |
| 7ciq/7dyn | unscorable (0/10 valid) | post-cutoff |

The single pair that recovers its crystallographic displacement — the only
responsive pair whose state difference exceeds its own same-state wander, and the
project's one genuine success — **was in the training data**. And the two families
Saif identified as collapsing hardest, EPRSPSHSM and RRFSRSPIRR, are **entirely
post-cutoff**.

### The careful version of the claim

Training membership is **necessary but not sufficient** here, and that distinction
is the whole point:

* **4no0/4no2** is a training pair whose crystals differ by **2.54 Å** — the
  largest in the benchmark — and it recovers **3.1%**.
* **3fqt/3fqu** is a training pair at **−8.8%**.

So this is **not** simply memorisation. Being in the training set does not confer
state-dependence. But the converse is unrefuted: **no post-cutoff pair shows
state-dependence, and the only pair that does is one the model has already
seen.** On current evidence those two accounts cannot be separated.

## Consequences

1. **No recovery number may be quoted without the train/post label.**
   `scripts/score_state_contrast.py` now carries `RELEASED` and
   `seen_in_training()` and prints `seen` in every row. It returns `MIXED`
   rather than guessing for a straddling pair, so adding one cannot be silently
   mislabelled.

2. **A fix evaluated mainly on pre-cutoff records measures recall.** The honest
   test set for any intervention — parent typing included — is the 9 post-cutoff
   records. That is also where the gate bites hardest: 7ciq/7dyn, the pair with
   zero chemically valid sample pairs, is post-cutoff.

3. **The two confounds compound.** Post-cutoff records in this benchmark are the
   2021–2022 phospho depositions, which are also the ones carrying two
   phosphosites and therefore the worst covalent-validity survival. "Post-cutoff"
   and "hard to get a valid sample for" are not independent here, and neither is
   cleanly separable from "collapses onto one conformer".

4. **4NNY/4NNX needs its second seed before it carries any weight.** It was
   already flagged as unreplicated at a second seed. It is now also the only
   success *and* a training record. Three reasons for caution on the one result
   the project leans on.

## What would separate the accounts

* **Hold out post-cutoff records only** and report any intervention on them
  separately, never pooled. Cheap: a relabelling of tables already produced.
* **A sequence-identity check against the training set**, not just a date check.
  A post-cutoff record whose peptide and allele both appear in a pre-cutoff
  entry is not really held out. 4NNY/4NNX and 4NO0/4NO2 share the peptide
  RQASIELPSMAV, so within-family leakage is already present *inside* the
  training block; the same could hold across the cutoff.
* **Boltz-2** has a later cutoff (2023-06-01), so it would make *more* of this
  benchmark training data, not less. Any move to Boltz-2 must redo this table.

## Limits
* Dates are *initial release* dates. Boltz-1's filter is on release date, so this
  is the right field, but a re-released or revised entry could in principle have
  an earlier original deposition — not checked.
* Membership in the released PDB set before the cutoff is not proof the entry
  survived Boltz-1's own resolution (≥9 Å) and assembly filters. These are
  crystal structures of ordinary resolution, so exclusion is unlikely, but it is
  unverified.
* This says nothing about *our* fine-tuning splits, which are a separate
  question; `data/processed/train_ids.txt` governs those.
