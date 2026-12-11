# Truth-free interface features for reranking: first result is negative

Status: PRELIMINARY. The machinery is built and correct; the detectability
claim is not established, because only 12 predictions with coordinates and
truth exist on disk. Read section 4 before quoting anything here.

## 1. Why this was worth building

`reports/RESULT_rerank_downside.md` established that trusting the model's own
top-ranked sample is a bad trade: median downside 1.137 A against median upside
0.617 A, unfavourable on **88 of 99** records, ratio **2.16x**, worst case
11.95 A. It also established that the model cannot see this. Within-record
Spearman against peptide RMSD:

| feature | rho | uses truth? |
|---|---|---|
| groove_rmsd | +0.072 | no |
| lddt_intra (predicted lDDT) | -0.084 | no |
| pep_internal | +0.786 | **yes, unusable at inference** |

The groove looks the same whether the peptide is 3 A out or 12 A out. That is
the first real argument for scoring the interface with something the model did
not produce, which is the honest version of the DeepRank question.

## 2. What was built

`scripts/interface_score.py`, CPU-only and truth-free. Per prediction:

- `bsa` buried surface area, SASA(pep) + SASA(rec) - SASA(complex)
- `pep_buried_frac` fraction of the peptide's own surface buried
- `n_contact_4`, `n_contact_5` peptide-receptor heavy-atom pairs within 4/5 A
- `coulomb`, `lj` coarse electrostatic and steric proxies

`coulomb` and `lj` are **not** energies in kcal/mol and must never be reported
as such. Charges are assigned by formal group, radii are generic per element,
screening is a distance-dependent dielectric. They are monotone proxies, built
because the cheap version of a hypothesis is worth running before the expensive
one.

One bug found and fixed during development, recorded because it produced
plausible-looking wrong numbers: `pep_buried_frac` was first computed as
`(SASA_pep - (SASA_complex - SASA_receptor)) / SASA_pep`. That is wrong, because
`SASA_complex - SASA_receptor` is not the peptide's area in the complex -- the
receptor's own exposure also changes on binding. It returned buried fractions
above 1.0 (1.22-1.29), which is what caught it. The correct computation sums
per-atom areas over the peptide's atoms in the complex.

## 3. The result, and it is negative

Four records, three samples each, pretrained checkpoint, from
`runs/eval_val99/pre_min/structures/`. True RMSDs from the eval's own
`pep_rmsd` list, which is per-sample and aligns with `sample0/1/2`.

| record | sample | pep_rmsd | bsa | buried | contacts(4A) |
|---|---|---|---|---|---|
| 7phr | 0 | **0.453** | 1651.0 | 0.751 | 177 |
| 7phr | 1 | 0.596 | 1635.8 | 0.748 | 176 |
| 7phr | 2 | 0.572 | **1653.7** | 0.768 | 189 |
| 7rtd | 0 | **0.392** | **1866.0** | 0.713 | 200 |
| 7rtd | 1 | 0.420 | 1864.8 | 0.721 | 179 |
| 7rtd | 2 | 0.450 | 1759.5 | 0.673 | 151 |
| 7rtr | 0 | 0.407 | **1842.6** | 0.701 | 165 |
| 7rtr | 1 | **0.325** | 1797.2 | 0.704 | 191 |
| 7rtr | 2 | 0.369 | 1783.0 | 0.700 | 183 |
| 8d5q | 0 | **0.730** | 1795.9 | 0.725 | 211 |
| 8d5q | 1 | 0.753 | **1842.8** | 0.721 | 182 |
| 8d5q | 2 | **2.322** | 1836.5 | **0.729** | **236** |

Picking the highest-BSA sample agrees with truth on **1 of 4** records, which
is chance with three samples.

**The informative row is 8d5q sample2.** It is the only gross outlier in this
set: 2.322 A, **3.2x** its siblings. It has the **highest** buried fraction of
the three (0.729) and the **most** contacts (236 against 211 and 182). Its BSA
is second-highest. Every burial and contact feature ranks the worst prediction
as among the best.

The model's own features fail the same way: 8d5q's groove RMSDs are 0.834,
0.617, 0.684, so sample2's groove is *better* than sample0's.

## 4. The mechanism, and why this is not just a null

A peptide 2.3 A out is **still fully seated in the groove**. It is shifted
along it -- a register error -- so it buries the same surface, against the same
walls, and can make *more* contacts than a correctly placed peptide.

Buried surface area detects **out of the groove**. The failure mode here is
**in the groove, wrong register**. Those are different quantities and surface
area cannot separate them. This was the single most obvious outlier detector
available and the obvious reason it should work does not apply to the errors
this model actually makes.

A testable consequence: BSA should still catch the *gross* failures. The
downside analysis has a worst case of 11.95 A (7wkj: 2.08 / 3.68 / 15.63), and
a 15.6 A peptide is very likely not in the groove at all. So BSA may be worth
keeping as a tail detector while being useless for the common case.

## 5. What this does NOT establish

Four records. Twelve predictions. **One** genuine outlier. Nothing here is a
detectability measurement, and "1 of 4" is not a statistic. Specifically not
established: that BSA fails in general, that it works on gross failures, or
that the register-error explanation is correct rather than merely consistent.

## 6. The actual blocker, which is infrastructural

The best-of-100 pools (`runs/eval_val99/bon_pre_s{1..5}`,
`bon_abrupt1_s{1..5}`, jobs 3655494/3655495) kept **metrics only**. Their JSONL
has `pep_rmsd`, `groove_rmsd`, `lddt_intra` and the rest, but **no
coordinates**. That is exactly why `groove_rmsd` and `lddt_intra` detectability
were computable while no structure-based feature was, and it is the real reason
the DeepRank line stalled -- not neglect, but that the evaluation pipeline
discards the structures any physics-based rescorer needs.

Only `pre_min` and `ft_min` saved structures, 4 records x 3 samples each.

So the decisive experiment is a sampling run that **retains coordinates**:
roughly 20 samples per record across the 99 validation records, one checkpoint
to start, which is about an hour of A100 time. Then within-record Spearman of
each feature against `pep_rmsd` is directly comparable to the +0.072 and -0.084
already on the record.

## 7. Honest bottom line for the talk

Do not promise that burial will do outlier rejection. The one outlier we can
see, it ranks best. Say that the model's own confidence is blind (-0.084),
that this motivates an external scorer, that the most obvious external scorer
fails on register errors for a reason we can state, and that the pipeline must
be changed to keep coordinates before the question can be answered properly.
