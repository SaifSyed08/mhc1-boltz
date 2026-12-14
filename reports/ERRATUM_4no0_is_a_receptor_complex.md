# CORRECTED 2026-12-14, SAME DAY: the conclusion below is WRONG. 4no0/4no2 is reinstated.

**This erratum retired the pair for a confound that the primary paper explicitly addresses, which
I had not read. Mohammed et al. report that LILRB1 was used as a CRYSTALLISATION CHAPERONE --
they could not crystallise the HLA-A2--RQA_Vnp complex conventionally -- that its binding site
involves the alpha3 domain and beta2m rather than the alpha1-alpha2 peptide-binding platform, and
that the peptides are identical in conformation whether or not it is bound. According to PubMed,
Mohammed et al., [DOI 10.18632/oncotarget.16952](https://doi.org/10.18632/oncotarget.16952).**

**The pair is reinstated as a SEPARATELY REPORTED SENSITIVITY ANALYSIS with an explicit
receptor-mismatch caveat: see `RESULT_4no_sensitivity_analysis.md`. It is not folded back into
the headline set, because an input-composition mismatch between the two members is real even
when the conformational confound is not.**

**The standing rule this produced: check the original experimental paper before excluding a
biologically unusual record. The chain-composition evidence below is accurate and is retained;
only the inference drawn from it was wrong. Note that the same failure nearly ran the other way
-- the pair was first INCLUDED without reading the paper either.**

---

# ERRATUM: 4no0/4no2 is not a phosphorylation pair. Retire it, do not repair it.
Found 2026-12-14 while scoping the re-featurisation that PLAN_replication.md step 3 called for.

**4NO0 is an MHC-I--peptide--LILRB1 complex. 4NO2 is MHC-I--peptide alone. The 2.540 A
displacement between them -- the LARGEST in the benchmark, and the reason the pair was labelled
`responsive` -- is confounded with inhibitory-receptor binding and cannot be attributed to
phosphorylation. The planned re-featurisation would have let the shared-atom guard pass while
leaving the confound untouched, because dropping the chain from the INPUT does not remove the
receptor's effect from the CRYSTAL, and the crystal is what the scoring target is built from.
The pair is retired as a replication target.**

## The evidence
Chain composition of every benchmark pair, read from the processed structures (residue counts per
polymer chain):

| pair | A | B | verdict |
|---|---|---|---|
| 3fqt/3fqu | 9, 98, 275 | 9, 98, 275 | matched |
| 3fqw/3fqx | 9, 98, 275 | 9, 98, 275 | matched |
| 4nny/4nnx | 9, 99, 274 | 9, 99, 274 | matched |
| 7s7e/7s7f | 9, 100, 275 | 9, 100, 275 | matched |
| 7ciq/7cir | 10, 100, 276 | 10, 100, 276 | matched |
| 7ciq/7dyn | 10, 100, 276 | 10, 100, 276 | matched |
| 7rzd/7rzj | 9, 100, 275 | 9, 100, 275 | matched |
| 7s8f/7s8a | 9, 100, 275 | 9, 100, 275 | matched |
| **4no0/4no2** | **12, 99, 195, 276** | **12, 99, 274** | **extra 195-residue chain in A** |
| 4no5/4no3 | 9, 98, 275 | 9, 99, 274 | matched (lengths differ by 1-2; chain count equal) |
| 5iek/5ieh | 9, 100, 277 | 9, 100, 277 | matched |

The extra chain begins `PKPTLWAEPGSVITQGSPVTLRCQGGQETQEYRLYREKKTAPWITRIPQELVKKG`, which is the
D1-D2 ectodomain of **LILRB1 (ILT2 / LIR-1)**, an inhibitory receptor that engages MHC-I. So the
unmodified member of the pair is receptor-bound and the phosphorylated member is not.
(The 276-vs-274 heavy-chain difference in the same row is a construct-length difference, not a
second extra chain; only the 195-residue entry is an extra polymer.)

## Why this is not fixable by input preparation
The scoring target is the crystal A->B difference vector. Re-featurising 4no0 without LILRB1
changes what the model is CONDITIONED on; it does not change what the crystals SHOW. Any recovery
measured against that vector would be measured against phosphorylation PLUS receptor withdrawal,
with no way to apportion it. The guard would pass and the number would be meaningless -- the worst
combination, because it looks like a result.

## What this does and does not touch
* **No published number changes.** The shared-atom guard refused this pair from the start, so no arm
  has ever guided 4no2 against 4no0. The guard was right for a reason better than the one recorded:
  I logged it as a technical chain-count mismatch; it is in fact a biological confound.
* **The benchmark's "responsive" count drops from four pairs to three** (4nny/4nnx, 7ciq/7cir,
  7ciq/7dyn), and the largest displacement in the benchmark is no longer 2.540 but 2.314 A (7dyn).
  Every table that lists 4no0/4no2 as responsive needs this caveat beside it.
* **PLAN_replication.md step 3 is cancelled**, not deferred. There is no re-featurisation to do.
* 4no5/4no3 (borderline, 0.504 A) passes the composition check and remains a candidate.

## The generalisable lesson
A guard that refuses a case for a technical reason can be masking a scientific one. When a guard
fires, the question is not only "how do I satisfy it" but "what is it actually detecting". I spent
the previous session recording this refusal as an inconvenience to be engineered around.
