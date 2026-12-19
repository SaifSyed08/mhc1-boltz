# AUDIT: pretrained exposure vs our train_ids, and how far the training set can actually expand

Date: 2026-12-19. Author: saifsyed08. No GPU compute.

## 1. Exposure — the post-cutoff labels hold, but only on release date

Boltz-1 trains on **all PDB structures released before 2021-09-30** (same cutoff as
AlphaFold3), per the preprint
([PMC11601547](https://pmc.ncbi.nlm.nih.gov/articles/PMC11601547),
[PDF](https://gcorso.github.io/assets/boltz1.pdf)). **Release** date, not deposition.
That distinction decides the whole question:

| record | deposited | released | pre-cutoff on deposit? | in Boltz-1 pretraining? |
|---|---|---|---|---|
| 7CIQ / 7CIR / 7CIS | 2020-07-08 | 2022-03-09 | **yes** | **no** |
| 7DYN | 2021-01-22 | 2022-03-09 | **yes** | **no** |
| 7RZD / 7RZJ | 2021-08-27 | 2022-11-02 | **yes** | **no** |
| 7S79 / 7S7E / 7S7F | 2021-09-15 | 2022-11-02 | **yes** | **no** |
| 7S8A / 7S8F | 2021-09-17 | 2022-11-02 | **yes** | **no** |

**Every "post-cutoff" structure was deposited BEFORE the cutoff** — 7S8A and 7S8F by
thirteen days. The designation is correct, but it rests entirely on using release date,
and would invert completely under deposition date. It should never be quoted without
saying which.

All benchmark pairs (4nny/4nnx 2014, 3fqt/3fqu 2009, 3fqw/3fqx 2009, 4no* 2014,
5iek/5ieh 2016) and all 13 pVIPR records (2004–2017) were released well before the
cutoff and **are in Boltz-1's pretraining**.

### The consequence we have been getting backwards

**The five post-cutoff pairs are the only records in this project genuinely unseen by
the pretrained model.** Two of them are also responsive: **7ciq/7cir (1.843 Å) and
7ciq/7dyn (2.314 Å)** — the two largest displacements in the benchmark after the
retired 4no0/4no2.

`PREREG` Amendment 3 set them aside as "a different category, reported separately."
That is right for the *splice transfer* question, where the comparison must be against
pretraining-seen pairs. It is **exactly backwards for the generalisation question**,
where they are the only honest test available. Both framings need to coexist and be
labelled.

Caveat: 7CIQ is shared between the two pairs and all four (7CIQ/7CIR/7CIS/7DYN) carry
the same peptide RRFSRSPIRR, so this is still **one family** — `n_families = 1`, just
an unseen one.

## 2. Dataset expansion — matched pairs are an evaluation requirement, not a training one

Training needs individual modified peptide–MHC structures; only the displacement-vector
evaluation needs matched pairs. Census via the RCSB search API (modified monomer in a
polymer entity ∧ full-text "histocompatibility"), then each hit classified I/II by
presence of β2-microglobulin.

| PTM | MHC-associated entries | already used | **unused, class I** | unused, class II |
|---|---:|---:|---:|---:|
| SEP (phosphoserine) | 23 | 12 | **6** | 1 |
| CIR (citrulline) | 35 | 5 | **0** | **29** |
| TPO | 1 | 0 | 0 | 0 (the one hit is a false positive) |

**The headline, and it corrects my first read of these numbers.** Citrulline looked
like it tripled the pool — 30 unused MHC structures. **Twenty-nine of the thirty are
class II (HLA-DR)**, and the remaining one (2w65) is an anti-citrullinated-collagen Fab,
not an MHC complex at all. **There are zero unused class I citrulline structures**: the
15 already in the pVIPR census are the entire class I citrulline literature.

**Class I additions actually available: six.** `3bgm`, `3bh8`, `3bh9`, `3bhb`, `3fqr`
(all HLA-A2, released 2008–2009, pre-cutoff) and `7s8e` (HLA-B7, released 2022-11-02,
**post-cutoff**). `3fqr` is already named as a holdout candidate in
`LEDGER_every_direction.md`.

**But the 29 class II citrullinated structures are legitimate training data** under
exactly the distinction above: the chemistry and the groove-bound peptide geometry are
the thing being learned, and a matched partner is not needed to learn them. They are
not usable for the class I displacement evaluation. Nearly all are pre-cutoff (23 of
29), so they are already in Boltz-1's pretraining — which means adding them to a
*fine-tune* is a reweighting, not new information.

So the realistic picture: **+6 class I structures, or ~+35 if class II is admitted**,
against roughly 22 currently used. That is a real expansion but not a transformation,
and the pre-cutoff status of almost all of it limits what it can prove.

### Not yet audited
Other experimentally supported conformational change — within-crystal altloc pairs
(1ogt, 5ib3, 5ib4, 5deg already found this way), same peptide across alleles, and
non-PTM conformational pairs. The altloc route looks the most promising untapped source
and is cheap to census.

**TPO caution:** the single TPO hit was `6u1n`, a muscarinic receptor. The full-text
filter has false positives; every count above was confirmed by per-entry lookup.
