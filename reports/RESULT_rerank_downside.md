# Does a reranker hurt? Yes, 2.16x more than it helps — and the model's own confidence is blind to why

2026-12-10. `RESULT_bestofn.md` asked what a reranker could BUY. It never asked
what one could COST, and only the second question can leave you worse off than
doing nothing. Same 100-sample pools, no new inference.

## 1. The asymmetry

A ranker picks one sample. With no ranker you take an arbitrary one, expected
error = pool **mean**. A perfect ranker gives the **min**; a perverse one the
**max**. So `upside = mean - min` and `downside = max - mean`.

| | pretrained | fine-tuned |
|---|---|---|
| median upside | 0.617 Å | 0.236 Å |
| median downside | **1.137 Å** | **0.329 Å** |
| downside exceeds upside on | **88 of 99 records** | 73 of 99 |
| mean downside / mean upside | **2.16×** | 1.41× |
| worst single downside | **11.95 Å** (7wkj) | 4.53 Å (7t5m) |

The sampling distribution is strongly right-skewed. 7wkj: min 2.08, mean 3.68,
**max 15.63**. 7ow4: 2.47 / 5.25 / 14.96.

**So the honest answer to "does a reranker hurt?" is yes, substantially, and on
most records.** A scorer of unknown quality is an unfavourable bet by about
two to one. This is a stronger argument against adopting a rescorer uncritically
than the 0.180 Å ceiling was, because the ceiling only bounded the gain.

## 2. But the same asymmetry is the case FOR a particular kind of scorer

A ranker does not have to find the best sample. **It only has to avoid the
tail**, and the tail is where all the mass is: rejecting the worst decile is a
much easier problem than selecting the best, and by these numbers it has
roughly twice the leverage. "Reject outliers" and "pick the winner" are
different tasks and the project has been treating the second as the only option.

So the question becomes: are the catastrophic samples detectable **without the
answer**?

## 3. They are not detectable by anything currently computed — including the model's own confidence

Best decile vs worst decile of `pep_rmsd`, within record:

| record | decile | pep_rmsd | groove_rmsd | lddt_intra |
|---|---|---|---|---|
| 7wkj | best 10% | 2.56 | 3.30 | 0.820 |
| 7wkj | worst 10% | **6.95** | **3.14** | **0.821** |
| 7ow3 | best 10% | 3.01 | 2.95 | 0.858 |
| 7ow3 | worst 10% | **11.75** | **2.95** | **0.858** |
| 7ow4 | worst 10% | 10.47 | 3.08 | 0.866 |

Within-record Spearman against `pep_rmsd`, median over 99 records:

| signal | Spearman | reading |
|---|---|---|
| `groove_rmsd` | **+0.072** | nothing |
| `lddt_intra` | **−0.084** | nothing, slightly wrong sign |
| `pep_internal` | +0.786 | strong, but uses the truth — not a usable ranker |

**The groove is identical whether the peptide is 3 Å out or 12 Å out.** The
model builds the same groove every time and swings the peptide inside it. These
are not broken structures that a clash filter would catch; they are
geometrically clean complexes with the peptide in the wrong place. And the
model's own internal quality measure is **blind** to it: −0.084.

`pep_internal` tracking at +0.786 says the bad samples differ in peptide
*internal conformation*, not merely by a rigid-body shift — the peptide is
folded differently, not just placed differently. That is a real signal, it is
just only visible with the answer in hand.

## 4. What this means for DeepRank, stated as a decision

Three findings now bear on it and they do not all point the same way:

1. Ceiling: more sampling buys a constant 21-25% of existing error, with no
   predictable winners (`RESULT_bestofn.md`). **Against.**
2. Asymmetry: downside is 2.16× upside on 88 of 99 records. **Against**, and
   more strongly.
3. Blindness: the variance is enormous, and the model's own confidence has
   Spearman −0.084 against it. **For** — there is a large, real signal that no
   existing score occupies.

The reconciliation: **selection is a bad bet, rejection is an open problem with
real headroom, and nothing shipped today can do either.** A dedicated external
scorer is not redundant with the confidence head, because the confidence head is
not measuring this at all. That is a better argument for the rescorer direction
than the one the project started with — which was "the right pose is already
there and only scoring cannot find it", and which was retracted.

How this should be positioned when it is communicated is a separate
question and is kept out of this repo, which is public. See the private
notes.

## 5. The next experiment, and it is cheap

Nothing in the current dumps separates the deciles, so the test is whether
anything truth-free does. Candidates, all computable on structures already on
disk, no GPU:

- peptide-internal strain: bond lengths, angles, omega/Ramachandran outliers
- phosphate-oxygen to groove-arginine contacts (`phosphate_contacts.py`)
- buried fraction / packing of the peptide against the groove
- sample-to-sample consensus: distance from each sample to the pool medoid,
  which needs no truth at all and is the single most promising one, since a
  minority pose sits far from the consensus by construction

**Consensus-distance is the one to try first**: it is free, truth-free, and it
directly targets the tail rather than the winner.

## 6. Reproduce

```
python3 -I scripts/rerank_downside.py        # upside vs downside
python3 -I scripts/rerank_detectability.py   # decile split and the Spearmans
```
