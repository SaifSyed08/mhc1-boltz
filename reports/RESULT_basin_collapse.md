# One answer per sequence

Two experiments, both run on already-collected dumps, no new compute.

Everything here is in the **groove frame**: MHC heavy chains superposed on each
other (276 shared CA for the RRFSRSPIRR family), peptides then compared where
they sit. No peptide is ever superposed on another peptide. Superposition
residuals are reported and the code refuses any fit worse than 3.0 A.

Scripts: `scripts/conditioning_test.py`, `scripts/basin_collapse.py`.

**Checkpoint labels are not verified.** `conf_pre` is called "stock pretrained"
below because it is pretrained weights, but nothing in the repo records how that
eval was run, and the separate `pretrained` dump scores 0.24 A better (0.819 vs
1.055 top-1 median) -- most likely an alignment-depth difference. See
`RESULT_dataset_structure.md` section 5. Read every "stock pretrained" here as
"the `conf_pre` dump" until that is settled. The within-checkpoint comparisons,
which is all the conclusions rest on, are unaffected.

---

## 1. Does the phosphate reach the output?

7CIQ / 7CIR / 7DYN are the **same peptide sequence** (RRFSRSPIRR) on the same
allele, differing only in phosphorylation state. So each pair is a controlled
single- or double-site perturbation, and the pair 7CIR vs 7DYN differs at
**P6 alone** -- the exact site in question.

Response ratio = (how far apart the two predictions are) / (how far apart the
two deposited peptides are). 0 means the model returns the same structure
whatever chemistry it is given; 1 means it moves as much as reality does.

| pair | differs at | deposited | predicted | ratio | vs sampling noise |
|---|---|---|---|---|---|
| **stock pretrained** ||||||
| 7CIQ / 7CIR | P4 only | 1.869 | 1.405 | 0.752 | 1.03x |
| 7CIR / 7DYN | **P6 only** | 2.549 | 1.650 | 0.647 | 1.21x |
| 7CIQ / 7DYN | P4 + P6 | 2.255 | 1.171 | 0.519 | 1.14x |
| **fine-tuned (conf_abrupt1)** ||||||
| 7CIQ / 7CIR | P4 only | 1.869 | 1.229 | 0.658 | 1.35x |
| 7CIR / 7DYN | **P6 only** | 2.549 | 0.598 | **0.235** | **0.99x** |
| 7CIQ / 7DYN | P4 + P6 | 2.255 | 1.149 | 0.509 | 1.26x |

Two things follow.

**It is not a dead input.** Stock ratios are 0.52 to 0.75: the output does move
when the chemistry changes. A pure conditioning failure would sit near 0. So
"the model doesn't see the phosphate" is not supported.

**But the movement is barely above sampling noise.** The last column divides the
between-chemistry displacement by the within-chemistry spread over 3 redraws of
the *same* input. Every value is between 0.99 and 1.35. Changing the chemistry
moves the answer about as much as asking the same question twice does. After
fine-tuning, the P6 case reaches **0.99x** -- phosphorylating P6 moves the
prediction *less* than resampling the identical input.

With 3 samples the noise floor is itself a 3-point estimate; the ratios are the
robust part, the noise comparison wants more draws.

## 2. The movement goes to the wrong place

Each prediction against *both* deposited structures, groove frame, stock:

```
    pred(7CIQ) vs truth(7CIQ)  1.81      vs truth(7DYN)  0.93
    pred(7CIR) vs truth(7CIR)  1.88      vs truth(7DYN)  1.44
    pred(7DYN) vs truth(7DYN)  0.86
```

Given the **unphosphorylated** peptide, the model returns something twice as
close to the **phosphorylated** crystal as to its own. Same for 7CIR. So the
chemical signal arrives, and the structural prior overrules its direction.

Fine-tuning deepens it rather than fixing it: `pred(7CIR)` moves from 1.44 to
**0.65 A** from the wrong crystal while its own truth recedes from 1.88 to 2.32.

## 3. It is not about phosphate at all

Same matrix over every group of records sharing a peptide sequence. `*` marks
each row's nearest deposited structure.

| family | n | checkpoint | deposited spread (A) | nearest own | attractor | penalty (A) |
|---|---|---|---|---|---|---|
| RRFSRSPIRR | 3 | stock | 1.87 – 2.55 | 1/3 | 7DYN, 3/3 | 0.66 |
| RRFSRSPIRR | 3 | conf_abrupt1 | 1.87 – 2.55 | 1/3 | 7DYN, 3/3 | 1.59 |
| **VVVGADGVGK** (KRAS G12D) | 3 | conf_abrupt1b | 0.39 – 1.51 | 1/3 | 7OW4, 3/3 | 1.16 |
| **VVVGAGGVGK** (KRAS WT) | 2 | conf_abrupt1b | 2.15 | 1/2 | 7OW3, 2/2 | 0.44 |
| QASQEVKNW | 2 | conf_fam2 | 0.58 | 1/2 | 7R80, 2/2 | 0.14 |

"Penalty" is own-minus-nearest: how much worse the prediction scores against the
structure it was actually asked for.

**In all five groups the attractor is unanimous.** Every record in a family is
pulled to the same deposited entry, and only the attractor's own row is correct
-- 5 of 13 rows overall, which is what you get if the model emits one
conformation per sequence and the identity of the entry is discarded.

Three of these families contain no modified residue anywhere. The KRAS pair
differ by a single **somatic substitution** (G12D vs wild-type G12) and the two
wild-type entries are 2.15 A apart; predictions for both collapse onto 7OW3.
So whatever is being discarded is not phosphorylation specifically -- it is
whatever distinguishes co-deposited entries of one sequence: the modification,
the bound TCR, the crystal form.

This also absorbs the earlier TCR observation. 8 of 9 VVVGADGVGK predictions
landing nearest 7OW4 was read as a TCR effect; 7OW4 is simply this family's
unanimous attractor, and the same pattern appears in families with no TCR
anywhere. The TCR reading is unnecessary.

### Honest limits

- **QASQEVKNW is not evidence.** Its two crystals are 0.58 A apart and the
  penalty is 0.14 A, inside coordinate error. Counting it as a collapse is
  unfair. The load-bearing families are RRFSRSPIRR (1.87–2.55 A apart),
  KRAS WT (2.15 A) and KRAS G12D for the 7OW4-vs-rest split (1.41/1.51 A);
  within that family 7OW6 and 7PB2 are 0.39 A apart and should not be
  distinguished.
- 3 diffusion samples per record. Every spread and noise figure rests on 3
  values.
- 13 rows over 5 groups. The direction of the effect is consistent; the
  magnitudes are not yet precise.
- `conf_abrupt1b` and `conf_fam2` have **no provenance recorded anywhere in the
  repo** -- I do not know what training run produced them, so cross-checkpoint
  comparisons involving them are not safe. Within-checkpoint matrices are fine.
  This needs resolving before any of it is quoted.
- Whether the attractor is simply the most "canonical" conformer for that
  sequence, or specifically what the training set contained, is untested. The
  discriminating experiment is below.

## 4. What this makes worth running

The collapse framing changes which experiment is decisive. Not "is there enough
sampling" but "is the model's distribution conditioned on the entry at all".

1. **Does the attractor equal the training structure?** Check whether 7DYN,
   7OW4 and 7OW3 are in each checkpoint's training split, or have close
   homologs there. If yes, this is memorization of one conformer per sequence.
   If no, it is a genuine canonical-form prior. Cheap -- no GPU, just the split
   manifests -- and it separates two very different papers.
2. **Best-of-N at the family level**, not the record level. The question is not
   whether N draws reach a given truth, but whether the *set* of draws ever
   covers more than one deposited conformer. If 100 draws for 7CIR never leave
   the 7DYN basin, no rescorer helps and the fix is conditioning, not scoring.
   This is also the cleanest discriminator against the DeepRank direction.
3. **Matched-model check.** Run the same matrix for Protenix and AF3 on one
   family. If they share the attractor, it is a property of the data and the
   architecture family; if each has a different attractor, it is a training
   artifact. One number per row, so it is cheap to read.
4. **Physics on the two crystals.** Before asking whether physics improves
   predictions, ask whether any energy function separates the deposited
   conformers at all -- score 7CIR's and 7DYN's own peptides in their own
   grooves. If a scorer cannot tell the two *experimental* structures apart, it
   cannot rescue a collapsed sampler, and that kills the rescoring direction
   without spending a GPU hour.

Item 1 is the bottleneck: it decides whether the result is "memorizes one
conformer" or "has a canonical-form prior", and until it is settled the
mechanism sentence cannot be written. It needs the training split manifests.

## Verified figures

Conditioning: as tabulated, `scripts/conditioning_test.py`, groove residual
0.478 A for the 7CIQ/7DYN fit, 276 shared MHC CA, 10 shared peptide CA.
Basin matrices: `scripts/basin_collapse.py`, run 2026-12-07 on
`~/work/ls6-pull/eval_val99/{conf_pre,conf_abrupt1,conf_abrupt1b,conf_fam2}`.
Deposited-vs-deposited and predicted-vs-deposited matrices printed in full by
the script; rerun to regenerate.
