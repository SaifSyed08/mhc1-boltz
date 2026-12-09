# Does the fine-tuning gain concentrate in records the model already saw?

Computed 2026-12-08, `scripts/leakage_strata.py` and
`scripts/leakage_strata_absolute.py`. No GPU. This is the test that could have
killed the fine-tuning result, so it was run before anything went into a talk.

## 0. Answer

**No. The relative gain is flat across leakage strata, so the result is not
memorisation.** At matched alignment depth the fine-tune reduces median peptide
error by **34% to 50%** in every stratum with enough records to read, and the
ordering does not favour records similar to training.

**And a correction to my own first reading of this data.** The raw median
*differences* looked like the gain *grew* as records got less similar to
training (−0.12 Å at peptide identity ≥0.80 against −0.32 Å below 0.60), and I
briefly took that as evidence against memorisation in the strong direction.
**That was wrong.** Dissimilar records simply start with larger errors, so a
constant relative improvement produces a larger absolute one. In percentage
terms the ≥0.80 stratum is the *best* served (−49.8%), not the worst. The
defensible conclusion is **flat**, not inverted.

That mistake is the reason this report quotes absolute levels alongside every
difference.

## 1. How leakage was measured

Two axes, from sequence only.

* **`max_pep_id`** — highest positional identity between this validation
  record's peptide and any of the 914 training peptides, on **canonical**
  one-letter sequences, so SEP counts as S. A phosphopeptide and its unmodified
  twin are the same peptide for leakage purposes, which is the entire point.
  E7P (7S79) has no canonical letter and is mapped to S by hand.
* **`groove_seen`** — whether the record's alpha1/alpha2 (first 180 heavy-chain
  residues) appears in training exactly or at ≥0.99 identity.

Training set: 914 peptides, 602 distinct, 194 distinct grooves.
Validation: 99 records, **7** whose peptide is *exactly* in training, **73**
whose groove is seen.

`max_pep_id` distribution over the 99: exactly 1.00 → 8; 0.80–1.00 → 15;
0.60–0.80 → 5; 0.40–0.60 → 53; under 0.40 → 18.

(The 8 at identity 1.00 against 7 "exactly in training" differ because identity
is computed over the shorter sequence, so a 9-mer that is a prefix of a training
10-mer scores 1.00 without being the same peptide.)

Note this is **training** leakage, which is a different axis from the project's
existing "clean held-out" filter — that one removes only **selection** leakage
(records sharing a peptide with `subset30`, the checkpoint-selection set).

## 2. Matched alignment depth (`abrupt_mr` vs `pre_mr`), 99 records

| stratum | n | pretrained | fine-tune | diff | relative |
|---|---|---|---|---|---|
| peptide exactly in training | 7 | 1.6649 | 1.5563 | −0.1086 | **−6.5%** *(too few)* |
| peptide NOT in training | 92 | 1.1806 | 0.6926 | −0.4880 | **−41.3%** |
| max pep id ≥ 0.80 | 23 | 1.1332 | 0.5686 | −0.5646 | **−49.8%** |
| max pep id < 0.60 | 71 | 1.3144 | 0.7989 | −0.5155 | **−39.2%** |
| groove seen in training | 73 | 1.1027 | 0.6680 | −0.4346 | **−39.4%** |
| groove NOT seen | 26 | 1.4232 | 0.9365 | −0.4867 | **−34.2%** |

Replicated on an independent run pair (`conf_abrupt1` vs `conf_pre`): the same
ordering, peptide-not-in-training median −0.2832 Å, groove-unseen −0.3850 Å,
peptide-exactly-in-training **+0.0393 Å**.

**Reading:** 34–50% across every readable stratum. No concentration in seen
records; if anything the familiar-peptide stratum is slightly *worse* served.

## 3. MSA-enabled baseline (`abrupt_last_d1` vs `pretrained`), 99 records

| stratum | n | pretrained+MSA | fine-tune | diff | relative |
|---|---|---|---|---|---|
| peptide exactly in training | 7 | 0.9924 | 1.5931 | **+0.6007** | **+60.5%** *(too few)* |
| peptide NOT in training | 92 | 0.7937 | 0.6983 | −0.0954 | −12.0% |
| max pep id ≥ 0.80 | 23 | 0.6471 | 0.5373 | −0.1098 | −17.0% |
| max pep id < 0.60 | 71 | 0.8781 | 0.7746 | −0.1035 | −11.8% |
| groove seen in training | 73 | 0.7179 | 0.6808 | −0.0372 | −5.2% |
| groove NOT seen | 26 | 1.1790 | 1.0823 | −0.0967 | −8.2% |

Small and flat, −5% to −17%, consistent with
`reports/RESULT_msa_enabled_baseline.md`: the fine-tune **matches** an
MSA-using pretrained model rather than beating it.

## 4. The one real anomaly

**The 7 records whose peptide is exactly in the training set are the worst
stratum for the fine-tune, on both comparisons** — only −6.5% at matched depth,
and **60.5% worse** than pretrained-with-MSA (0.9924 → 1.5931 Å).

**RESOLVED 2026-12-09: it is one deposition group, so the anomaly is not a
result and should not be mentioned.** Explanation 2 below was correct.

| record | deposited | peptide | matching training records |
|---|---|---|---|
| 7R7V | 2021-06-25 | `QASQEVKNW` | 5im7 |
| 7R7X | 2021-06-25 | `QASQEVKNW` | 5im7 |
| 7R80 | 2021-06-25 | `QASQEVKNW` | 5im7 |
| 7R7W | 2021-06-25 | `QATQEVKNW` | 5inc |
| 7R7Y | 2021-06-25 | `QATQEVKNW` | 5inc |
| 7WBG | 2021-12-16 | `RRREQTDY` | 6lhf, 6lhh |
| 7DZN | 2021-01-25 | `TPQDLNTML` | 4u1h |

**Five of the seven are a single deposition group** — same date, and two peptides
differing at one position (S→T). Only 4 distinct peptides across the 7 records,
so the effective n is about 3, not 7. Nothing can be concluded and the stratum
should simply be reported as too small.

Not the EPR family and not the Zhao family, so the specific worry that prompted
the check (that it was EPR again) was wrong — but the general worry, that one
family was driving it, was right.

The two candidate explanations were:

1. Those records may be where pretrained-with-MSA is already near the floor
   (0.9924 Å) and the fine-tune's single-sequence regime cannot match a deep MSA
   on an easy target. **Still possible, now untestable at this n.**
2. They may be dominated by one family. **Confirmed — this is the answer.**

## 5. What this licenses

**Say:** the fine-tuning gain is not explained by training leakage — the
relative improvement is 34–50% at matched depth in every stratum with n ≥ 8,
including records whose peptide is nowhere near the training set and records in
grooves never seen.

**Do not say:** that the gain is *larger* on unseen records. That reads the
absolute differences while ignoring that unseen records start worse, and it is
the mistake section 0 corrects.

**Still open:** the 8 validation records carrying a train-peptide homolog were
previously flagged as an unquantified caveat (`RESULT_epr_family.md` §7, where
the exact-match count is 7). This report quantifies them and they do not drive
the result.

## 6. Reproduction

```
ssh ls6; cd $WORK/mhc1-boltz
python3 -I scripts/leakage_strata.py            # differences by stratum
python3 -I scripts/leakage_strata_absolute.py   # absolute levels, the ceiling check
```

Both route their model-vs-model comparisons through
`scripts/claim_checks.py::check_comparable`, which refuses a mean-against-median
comparison and refuses two non-identical record sets.
