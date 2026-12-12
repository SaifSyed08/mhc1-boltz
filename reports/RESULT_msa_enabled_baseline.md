# Is the fine-tuning gain measured against a handicapped baseline?

> **COMPARATOR CORRECTED 2026-12-11.** Earlier versions of this argument used
> **0.171 A** as "the" run-to-run noise level. That is wrong twice over, and the
> conclusion below does **not** depend on it.
>
> 1. **Wrong provenance.** 0.171 comes from `RESULT_epr_family.md:38`, whose own
>    audit at `:390` states it is *"an upper bound mixing seed and settings, not
>    seed-only noise"* -- the runs behind it predate seeding and never echoed
>    their settings. The properly measured per-record median |delta| is **0.162**
>    (`RESULT_run_to_run.md:46`).
> 2. **Wrong estimand, which matters more.** 0.171/0.162 is an **unpaired**
>    median |delta| between two independent runs. The effect it was compared
>    against is a **paired** median per-record effect. A paired comparison
>    cancels the shared per-record variance, so an unpaired spread is far too
>    strict a bar and will dismiss real effects as noise.
>
> **The correct comparator is the between-seed spread of the SAME recipe**, which
> this project measured: b9 run1 **-0.001** vs run2 **-0.081**, a ~0.08 A swing.
> The effect against the MSA-enabled baseline is 0.03-0.08 A -- the same size as
> seed variation of an identical recipe. That is the valid version of the
> cautious reading, and it is what the conclusion now rests on.
>
> Still owed: a proper **paired signed-rank test** on the per-record deltas
> (`runs/*/val_peptide_rank*.jsonl`), which is the only thing that can say
> whether 0.03-0.08 A is distinguishable from zero. Zero GPU; not yet run.


Settled 2026-12-08, `scripts/msa_enabled_comparison.py`. The short answer is
**yes, and the repo already said so in the right places — but the one report that
quantified it got the answer wrong, in the project's favour and then against it.**

## 0. Summary

1. **The handicap is real.** The headline matched-depth gain of −0.25 to −0.31 Å
   is fine-tune versus **pretrained denied its MSA**. Against pretrained with its
   full 2048-row MSA (median **0.8472 Å**, mean 1.2131), the fine-tune's
   advantage is **0.03 to 0.08 Å** — three to eight times smaller.
2. **But `reports/ls6/RESULT_triage.md` §2's conclusion is refuted.** It states
   that on the clean held-out set "**no comparison excludes zero**". Recomputed
   with the corrected clustering and the estimand it actually prints, **4 of 9
   arms exclude zero** on the clean held-out set (3 of 9 on the pooled-record
   estimand).
3. **And the cautious reading still wins, for a reason neither report gives.**
   The effect against the MSA-enabled baseline is 0.03–0.08 Å, **the same size as
   the between-seed spread of an identical recipe** (b9 run1 −0.001 vs run2
   −0.081). See the comparator banner at the top of this file: the earlier
   version of this sentence compared it to a 0.171 Å *unpaired* spread, which is
   the wrong estimand for a paired effect.
   Five of nine arms contain zero, and two arms of the same recipe disagree
   (b9 run1 is −0.001, b9 run2 is −0.081). Training-seed variation is larger
   than the effect.

So: **"an MSA-free fine-tune matches pretrained using its full MSA" is the
correct claim.** "Beats" is not. That is exactly what `GOAL.md:33-34` and
`RESULT_round6.md:122-130` already say, and what `RESULT_epr_family.md` §1
already flags — the scoping was never hidden. What was wrong was the evidence
offered for it.

## 1. Why the triage numbers were wrong, twice over

### (a) The clustering

`scripts/clustered_tests.py` defines the peptide key as
`SEQ.get(rid, "").replace("X", "?")` — every modified residue becomes the same
wildcard, so `EPRXPSHSM` and `EPRSPSHSM` are two peptides.

The principled key is the RCSB polymer entity's canonical one-letter code,
`pdbx_seq_one_letter_code_can`, which **already collapses modifications to their
parent residue**. Checked across all 99 records, the non-standard peptide
residues are:

| residue | records | canonical code |
|---|---|---|
| SEP (phosphoserine) | 7CIR 7CIS 7DYN 7RZJ 7S7F 7S8A 7S8E | collapses to `S` |
| OSE | 7S7D | collapses to `S` |
| QM8 | 7NDT 7NDU | collapses to `L` |
| DPN | 7P0A | collapses to `F` |
| **E7P** | **7S79** | **left as `X`** |
| MYR (myristoyl lipid) | 7WT3 | `X` — correctly, not a peptide modification |
| QMB (ligand-like) | 6ZKY | `X` — correctly, not a peptide modification |

So the canonical code is right on six of seven and **E7P in 7S79 is the single
exception**, mapped to `S` by hand. That takes the count **70 → 69**.

### (b) The record set, which follows from (a)

**7S8A is in `subset30`** (`data/processed/subset30_ids.txt`, line 17) and its
canonical peptide is `EPRSPSHSM`. Once 7S79's E7P collapses, 7S79 shares that
peptide, so 7S79 is itself selection-leaked and leaves the clean held-out set.
The clean filter removes **19** held-out records, not 18:

```
7dyn 7n2r 7n2s 7na5 7nmd 7nmf 7ow6 7pb2 7pbe 7re7 7rtd 7rzd 7rzj 7s79 7s7d
7s8e 7s8f 7sig 7sih
```

Clean held-out is **50 records / 41 peptides**, not 51/42.

### (c) The estimand

Triage §2 says "cluster-bootstrap 95% CIs on the paired median" while printing a
**clustered** median (median of per-peptide means). Those are different
statistics. This is the same mismatch `scripts/claim_checks.py::check_estimand`
was added for after the EPR audit, and here too the mismatch was costing a real
result rather than manufacturing one.

## 2. The recomputation

Fine-tune minus pretrained-with-full-MSA, negative = fine-tune better. Peptides
are the resampling unit, 20000 draws, paired per record, identical record sets on
both sides (enforced by `check_comparable`). Clean held-out = 50 records / 41
peptides throughout.

| arm | clustered median | 95% CI | pooled-record median | 95% CI |
|---|---|---|---|---|
| abrupt run1 | **−0.0793** | [−0.1370, −0.0059] **excl** | −0.0568 | [−0.1163, −0.0059] **excl** |
| abrupt run1b | **−0.0613** | [−0.1199, −0.0036] **excl** | −0.0434 | [−0.1098, +0.0040] cont |
| abrupt run2 | **−0.0696** | [−0.1518, −0.0332] **excl** | −0.0557 | [−0.1151, +0.0248] cont |
| abrupt run2b | −0.0543 | [−0.1402, +0.0002] cont | −0.0577 | [−0.1046, +0.0073] cont |
| b9 run1 | −0.0013 | [−0.0444, +0.0845] cont | −0.0120 | [−0.0616, +0.0523] cont |
| b9 run1b | +0.0104 | [−0.0587, +0.0941] cont | −0.0235 | [−0.0587, +0.0690] cont |
| b9 run2 | **−0.0812** | [−0.1291, −0.0069] **excl** | −0.0783 | [−0.1319, −0.0069] **excl** |
| b9 run2b | −0.0305 | [−0.1237, +0.0100] cont | −0.0586 | [−0.1148, −0.0010] **excl** |
| taper | −0.0340 | [−0.1526, +0.0075] cont | −0.0207 | [−0.1046, +0.0749] cont |

**Clean held-out tally: clustered 4 exclude zero / 5 contain; pooled-record 3
exclude / 6 contain.** Against triage's claimed 0 of 8.

On all 99 the clustered estimand excludes zero on **7 of 9** arms; on held-out 69,
**7 of 9**.

## 3. What to say, and what not to

**Say:** at matched alignment depth the fine-tune beats pretrained by a
peptide-clustered **−0.248 Å** on the clean held-out set (CI [−0.561, −0.044]).
Against pretrained **using its full 2048-row MSA**, the same fine-tune is
**0.03–0.08 Å** better — significant on 4 of 9 arms and null on 5, with an effect
size smaller than the 0.171 Å run-to-run spread. **An MSA-free fine-tune matches
an MSA-using pretrained model on this benchmark.**

**Do not say:** that the fine-tune beats pretrained outright, or quote −0.25 Å
without the words "at matched alignment depth" attached. The two comparisons
differ by a factor of 3 to 8 and are routinely conflated.

**Do not say** either that the MSA-enabled comparison is flatly null. It is not;
that was an artifact of a wrong clustering and a mismatched estimand. It is
*arm-dependent and smaller than the noise*, which is a different and more
defensible statement.

## 4. The caveat that outranks all of this

0.03–0.08 Å is inside the measured run-to-run spread, and **two runs of the same
recipe disagree**: b9 run1 gives −0.001 and b9 run2 gives −0.081. That is
training-seed variation exceeding the effect being measured. Until the
sequence-level re-split and retrain (`GOAL.md` item 1) is done, the MSA-enabled
comparison should be treated as **consistent with a null** even though 4 arms
clear zero.

## 5. Reproduction

```
ssh ls6; cd $WORK/mhc1-boltz
python3 -I scripts/msa_enabled_comparison.py
```

Every row passes `check_comparable` (same records, same statistic), `check_row`
(printed n against computed n) and `check_estimand` (CI matched to the statistic
printed).
