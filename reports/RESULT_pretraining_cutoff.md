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


# 70 of our 99 validation records are inside the pretraining window of every model we would benchmark

Computed 2026-12-09 from `data/rcsb_meta.json` deposition dates. Local, no GPU,
no cluster. **This is the most consequential thing found this week and it
changes how three separate results must be described.**

## 0. The number

Boltz-1, AlphaFold 3 and `protenix_base_default_v1.0.0` all share a training
data cutoff of **2021-09-30**. Against that date, our 99 validation records:

| | n |
|---|---|
| deposited **after** 2021-09-30 — genuinely unseen by all three | **29** |
| deposited **on or before** 2021-09-30 — inside all three models' training window | **70** |

By deposition year: 2020 → 5, 2021 → 75, 2022 → 19.

**And every structure in both phospho families we present is pre-cutoff:**

| record | deposited | status |
|---|---|---|
| 7CIQ | 2020-07-08 | in pretraining |
| 7CIR | 2020-07-08 | in pretraining |
| 7CIS | 2020-07-08 | in pretraining |
| 7DYN | 2021-01-22 | in pretraining |
| 7S79 | 2021-09-15 | in pretraining |
| 7RZD | 2021-08-27 | in pretraining |
| 7S8F | 2021-09-17 | in pretraining |
| 7S8A | 2021-09-17 | in pretraining |

## 1. The language problem, which is the urgent part

**"Held-out" in this project has always meant "held out from OUR fine-tuning".
It has never meant the pretrained model had not seen the structure.** A reader
— or Dima — will hear the second meaning. On 70 of 99 records it is false.

Every report using "held-out", "clean held-out" or "unseen" needs the qualifier
*held out from fine-tuning*. The genuinely-unseen-by-anyone set is the 29
post-cutoff records, and that set has never been analysed separately.

## 2. What it does to each result

### (a) The fine-tuning gain — unaffected, and if anything conservative

On pre-cutoff records the *pretrained baseline* has seen the answer during its
own pretraining. Our fine-tune has to beat a partly-memorising baseline. That
makes the measured gain **harder** to achieve, not easier, so result (c) is not
inflated by this. The honest caveat is narrower: the gain is largely measured on
records inside the baseline's training window, so it is not a test of
generalisation to new structures. **Pending**: the same comparison restricted to
the 29 post-cutoff records. Blocked on cluster access, script written
(`scripts/cutoff_strata.py`).

### (b) The phospho finding — substantially STRENGTHENED

This is the good news, and it is large.

**Boltz-1 pretrained has 7CIQ and 7CIR both in its training set** — deposited
2020-07-08, fifteen months before the cutoff — **and still cannot distinguish
them.** The claim stops being "the model fails on phospho chemistry it has never
seen" and becomes:

> The model was trained on both the phosphorylated and unphosphorylated
> structures of the same peptide and still predicts them the same way.

That is a sharper result than a generalisation failure, and it is **not** what
ConforMix or Ramasamy et al. report (`reports/LITERATURE_phospho_prediction.md`).
Ramasamy's finding is that AF3 misses phospho-specific conformations across 109
pairs; neither paper makes the memorisation point. So the part of our phospho
story that had been pre-empted is no longer the whole of it: **"it ignores
chemistry that is in its own training data" is ours.**

### (c) The retrieval oracle — partly explained

`reports/RESULT_retrieval_baseline.md` found an oracle retrieval at 0.567 Å
beating every checkpoint. With 70% of the validation set inside everyone's
training window, a nearest-neighbour oracle is partly selecting donors the model
also memorised. That does not invalidate the honest-retrieval number (2.102 Å,
which the model beats by 1.233 Å) but it does weaken the oracle as an upper
bound on what is achievable.

## 3. What it does to the three-model benchmark — it stays fair

All three candidate models share the **same** 2021-09-30 cutoff, so a
three-model comparison is **not** biased by differential exposure. It is a fair
comparison; it is simply not a test of generalisation.

Two consequences for design:

* The headline arm should be the **29 post-cutoff records**, with n=29 stated.
* `protenix_base_20250630_v1.0.0` (cutoff 2025-06-30) has seen **everything**,
  including all 2022 depositions. That makes it a free and deliberate **leakage
  probe**: the gap between it and the 2021-09-30 model on our post-cutoff records
  measures how much memorisation is worth, at no extra setup cost.

That second point turns the problem into an experiment, and it is the single
cheapest interesting thing available right now.

## 4. Reproduction

```
python3 -I scripts/cutoff_strata.py     # needs runs/eval_val99, i.e. the cluster
```
The record counts above need only `data/rcsb_meta.json` and run anywhere.
