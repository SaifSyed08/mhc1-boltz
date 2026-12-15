# AlphaFold 3 does respond to the phosphate on 7S8A, and does not on 7CIR

Date: 2026-12-15. Jobs 3682302 + 3682333 (10 of 16 records; maintenance cut the rest).
Native AF3 on LS6, MSA-enabled inputs, 3 seeds x 5 samples = 15 per arm.

## The arm is valid

```
model       fam         n   median   best
preds_msa   epr_msa    112     0.38   0.35
preds_msa   zhao_msa    64     0.23   0.17
GATE PASSED
```

Groove fit 0.23-0.38 Å against a <2 Å standard, and against **15.22 Å** for the MSA-free
sweep that preceded it (`RESULT_af3_msafree_fails_the_fold_gate.md`). Peptide accuracy is
good on `epr` (0.35-0.86 Å median) and mediocre on `zhao` (2.49-2.64 Å).

## The test, with a confidence interval instead of a cutoff

`protenix_score.py` reports ratio = median(cross) / median(within) and labels it from
hard-coded cutoffs. A cutoff is not a test, so `chem_response_ci.py` bootstraps it over
sample indices, 10,000 draws, dropping pairs whose original indices coincide (a prediction's
distance to itself is 0, and keeping those would deflate the within-arm median and inflate
every ratio — the direction that would flatter the finding).

```
 family/record                n   ratio             95% CI
 epr_msa/7rzd             15/15   0.981   [ 0.894,  1.064]   yardstick, no modification
 epr_msa/7s8f             15/15   0.972   [ 0.894,  1.062]   yardstick, no modification
 zhao_msa/7ciq            15/15   0.964   [ 0.816,  1.089]   yardstick, no modification
 epr_msa/7s8a             15/15   1.329   [ 1.148,  1.524]   PHOSPHORYLATED
 zhao_msa/7cir            15/15   1.078   [ 0.889,  1.340]   PHOSPHORYLATED
```

**Three independent yardsticks agree.** Records with no modification in either arm — identical
inputs, so the distance is pure sampler noise — land at 0.964, 0.972, 0.981 with upper bounds
1.062-1.089. The statistic is well calibrated at this sample count.

**7S8A separates. 7CIR does not.** 7s8a's interval [1.148, 1.524] lies entirely above all
three yardstick upper bounds, so declaring the phosphate measurably changes what AF3 builds.
7cir's [0.889, 1.340] overlaps every yardstick, so on that record nothing has been shown.

## What this does and does not say

**It is a response in MAGNITUDE, not in direction.** The ratio asks whether the `mod` and
`nomod` predictions differ by more than sampling noise. It says nothing about whether the
difference resembles the real conformational change. This project has already recorded a model
that moves without moving correctly (`RESULT_mol1_responds_but_not_correctly.md`), and I made
exactly this error earlier today on the trunk-patching work, claiming directional specificity
from an amplitude result and having to withdraw it. So: **AF3 is input-sensitive on 7s8a. It
has not been shown to be structurally right about it.**

**The directional test needs a different comparison, and is not a small follow-up.** The
mod/nomod design varies the declared chemistry on ONE deposit, so `7s8a_nomod` has no crystal
of its own to be scored against — the deposit is the phosphorylated state. Measuring direction
needs the matched crystal PAIR (7rzd vs 7s8a for this family), which is the two-state
contrast the Boltz work uses, not this arm's design.

**So the "bigger than a Boltz bug" question stays open.** The hypothesis was that a flat
response is a property of the whole AF3-style family. On these two records AF3 is split: one
clears the noise floor, one does not. That is neither the family-wide null the hypothesis
predicted nor a clean refutation of it.

## Limits

* **Two modified records.** 7s79, 7cis and 7dyn were cut by the maintenance wall —
  7s79_mod and 7cis_mod wrote 0 samples, 7dyn never started. 7DYN carries the largest true
  differential in the Zhao family and is the most informative record still missing.
* **Training-set status unchecked.** AF3's cutoff is 2021-09-30 and these deposits are from
  around that period. If they are in its training data the accuracy numbers are optimistic —
  and the 7cir null becomes harder to excuse, not easier. The scorer's own epilogue asks for
  the matched-cutoff comparison before concluding anything, and that has not been run here.
* **Coverage does not reach the mechanistic pairs.** `sep18` carries 4nny/4nnx and 3fqt/3fqu
  and has no alignments on disk; see `AUDIT_msa_cache_is_keyed_on_length.md` for the exact
  five fetches needed.
* `epr`'s peptide numbers are much better than `zhao`'s (0.35-0.86 Å vs 2.49-2.64 Å), so the
  two families are not interchangeable evidence.
