# Estimand sweep: every bootstrap CI in reports/, checked against the number it sits beside

Run 2026-12-08, after the mismatch had produced two published wrong conclusions.
Approved as "an hour before the deck is cheap insurance".

## 0. Verdict

| producer | status |
|---|---|
| `scripts/clustered_tests.py` | **DEFECTIVE.** Computed one CI — a cluster-bootstrap of the **per-record** median — and printed it beside **both** a per-record and a clustered point estimate. Now fixed to compute and print both. |
| `scripts/confidence_test.py` | **CLEAN.** Its CI is a cluster-bootstrap of the pooled per-record differences and it is printed beside `median(d0)`, the per-record median. Estimands match. |
| `scripts/msa_enabled_comparison.py` | **CLEAN by construction** (written after the defect was known; reports both). |
| `src/step3_annotate.py` | **N/A.** "Bootstrapped" there refers to building a reference panel, not an interval. |

Affected reports: `reports/ls6/RESULT_triage.md` §2 and
`reports/RESULT_dataset_structure.md` (same four CIs, same source),
`reports/RESULT_epr_family.md` §1 and §7.
`reports/RESULT_run_to_run.md` has a **separate and worse** problem — its
peptide clustering cannot be reconstructed at all — and is flagged there.

**The error has a direction. In every case where the two intervals disagree, the
clustered interval is WIDER but FARTHER FROM ZERO**, so the defect consistently
*undersold* real results. That is counterintuitive and is the reason it survived:
nobody re-examines a caveat that makes their own result look weaker.

Why it goes that way: clustering replaces a peptide's several records with their
mean, which removes within-peptide pseudo-replication. Pooling restores it, and
those near-duplicate records pull the median toward zero. So the pooled interval
is tighter *and* less separated.

## 1. The defect, exactly

`tests()` returned `per` (per-record median), `clus` (clustered median = median
of per-peptide means) and one `ci`. The `ci` was:

```python
samp = [x for k_ in (random.choice(keys) for _ in keys) for x in byp[k_]]
meds.append(St.median(samp))
```

— resample peptides, then **pool all their per-record differences** and take the
median. That is the correct cluster-bootstrap interval for the **per-record**
median, and the wrong one for the clustered median. `show()` printed it once, at
the end of a line carrying both estimates, so it read as applying to whichever
number the reader was quoting — and the reports quote the clustered one, because
it is the estimate that respects the resampling unit.

A contributing cause worth recording: the file was hardcoded to
`C:/Users/Saif Syed/mhc1-boltz`, so **it could only ever run on the Windows box**,
which is why its intervals were never rechecked after that machine went away.
Now resolved from `__file__` with `MHC1_REPO` / `MHC1_EVAL_ROOT` overrides.

## 2. Where it changes the answer

Fine-tune vs **pretrained-with-full-MSA**, patched script, 10000 resamples of
peptides. Only the rows where the two intervals disagree:

| arm | set | per-record CI (what was published) | clustered CI (what belongs beside the quoted median) |
|---|---|---|---|
| abrupt run1, 6 samples | held-out 69 | [−0.094, +0.005] contains 0 | **[−0.114, −0.001] excludes 0** |
| abrupt run1, 6 samples | clean held-out | [−0.103, +0.016] contains 0 | **[−0.141, −0.006] excludes 0** |
| abrupt run1, 3 matched | clean held-out | [−0.114, +0.001] contains 0 | **[−0.129, −0.002] excludes 0** |
| abrupt run2, 3 matched | clean held-out | [−0.110, +0.009] contains 0 | **[−0.146, −0.022] excludes 0** |

The published triage/dataset-structure table is confirmed to be the **per-record**
column: its "abrupt run1, all 99" value of [−0.114, −0.018] matches the
3-sample-matched per-record CI exactly, and its clean-held-out [−0.114, +0.001]
likewise. So those reports quoted per-record intervals while stating that the
analysis had been redone "with peptide as the unit".

This reproduces, by a second and independent implementation, what
`scripts/msa_enabled_comparison.py` found: on the clean held-out set the
MSA-enabled comparison is **not** uniformly null. Two implementations, two
clusterings, same direction.

## 3. What does NOT change

**The conclusion of `RESULT_msa_enabled_baseline.md` stands, because it never
rested on the intervals.** It rests on effect size against noise: 0.03–0.08 Å
against a 0.171 Å run-to-run spread -- an invalid comparator, see the banner in
`RESULT_msa_enabled_baseline.md`; the load-bearing fact is the next clause --
and two runs of the same recipe disagreeing
(b9 run1 −0.001, b9 run2 −0.081). Fixing the intervals moves several arms across
zero; it does not make an effect smaller than the training-seed variation into a
result.

So the corrected statement is unchanged and now rests on the right evidence:
**an MSA-free fine-tune matches an MSA-using pretrained model**, and it is
"consistent with a null because the effect is smaller than the noise", not
"because no interval clears zero".

The matched-depth result (`RESULT_epr_family.md` §1, −0.248 Å clustered on the
clean held-out set) is likewise unaffected in substance: §8 had already replaced
its interval with the correctly-paired one, [−0.781, −0.109].

## 4. Standing rule, now mechanised

`scripts/claim_checks.py::check_estimand(point_name, ci_name)` refuses a point
estimate quoted with an interval for a different statistic. It compares **names**
deliberately: nothing in the numbers reveals which estimand a bootstrap targeted,
so the caller has to declare it and the two strings have to match. Every row in
`msa_enabled_comparison.py` passes it.

And the lesson that generalises past this bug:

> **A caveat that makes your own result look weaker still has to be correct.**
> Both occurrences of this defect were discovered only because something else
> forced a recomputation. Pessimistic errors get the same free pass that
> optimistic ones never would.

## 5. Reproduction

```
ssh ls6; cd $WORK/mhc1-boltz
python3 -I scripts/clustered_tests.py          # both intervals, each beside its own estimate
python3 -I scripts/msa_enabled_comparison.py   # independent implementation
python3 scripts/claim_checks.py                # self-test, 5 checks
```
