# No single pair carries the restraint — the set is the unit, and it is super-additive

`g63_tri_v2` removes ~40% of the phosphate error with three contact pairs at
once. This asks which one does the work. I had flagged that as **not
identifiable** because every arm applied all three; job **3673665** runs them
singly, at seed 202, `use_msa=true`, `N_msa 12424` verified before scoring,
n=10 per arm, position metric in the groove-180 frame.

## Singly, they are weak; together they are not

| arm | demand | P error (Å) | vs `free` | exact p | Holm |
|---|---|---:|---:|---:|---:|
| `g63_free_s202` | none | 2.874 ± 0.409 | — | — | — |
| **`g63_tri_v2`** | **all three** | **1.659 ± 0.487** | **−1.215** | 1.08e-05 | **5.4e-05** |
| `g63_invariant` | OG–Arg62 CZ | 2.338 ± 0.284 | −0.536 | 0.0056 | **0.022** |
| `g63_pair_arg62` | P–Arg62 NH1 | 2.413 ± 0.252 | −0.461 | 0.0113 | **0.034** |
| `g63_pair_glu163` | P–Glu163 OE1 | 2.647 ± 0.321 | −0.227 | 0.204 | 0.408 |
| `g63_pair_glu63` | P–Glu63 OE1 | 3.154 ± **2.016** | +0.280 | 0.886 | 0.886 |

## The set buys more than its parts sum to

The additivity check, under three estimators, because a conclusion that flips
with the estimator is not a conclusion:

| estimator | arg62 | glu63 | glu163 | **sum** | **all three** | |
|---|---:|---:|---:|---:|---:|---|
| mean | −0.461 | +0.280 | −0.227 | **−0.408** | **−1.215** | super-additive |
| median | −0.466 | −0.373 | −0.172 | **−1.011** | **−1.177** | super-additive |
| 20% trimmed | −0.508 | −0.247 | −0.226 | **−0.981** | **−1.155** | super-additive |

**The sign is robust; the magnitude is not.** Under the mean the set buys 3×
its parts, but the mean is distorted by one `glu63` sample (below). Under the
robust estimators the excess is only ~0.17 Å. So the claim I will make is the
weak one: **the pairs are not independent contributions, and no single pair
reproduces the set** — not "the set is three times better than its parts."

## `glu63` alone is unstable in both directions

Its σ is 2.016 Å against 0.25–0.41 for every other arm. Sorted:

```
free      2.32 2.42 2.46 2.55 2.81 2.85 3.21 3.28 3.35 3.49
glu63     1.07 2.21 2.27 2.28 2.31 2.60 2.94 3.27 3.73 8.85
arg62     2.15 2.16 2.23 2.24 2.31 2.41 2.42 2.49 2.77 2.96
```

The `+0.280` is **one sample at 8.85 Å**. Drop it and the arm reads −0.353;
its median is −0.373. And the *same arm produced the best single pose in the
entire experiment — 1.07 Å*, better than anything `free` or `arg62` reached.

This is not a global blow-up: `glu63`'s worst peptide Cα RMSD is **1.376 Å**,
*lower* than `free`'s 1.723. The backbone stays put and the phosphate alone
flies off. So the Glu63 demand is **bimodal** — it can place the phosphate
better than any other single pair, or send it 8.85 Å away, with the pose
otherwise intact.

## What this settles, and what it kills

- **`g63_pair_arg62` is the only single v2 pair that survives Holm.** The
  published-contact pair is the one with a reproducible solo effect.
- **The retracted "Glu63 carries the information" claim is now doubly dead.**
  It was non-identifiable; measured singly, Glu63 is the *least* reliable pair.
- **Super-additivity is the reason to stack.** `g63_stack6` (3673747/8) applies
  six family-conserved pairs together. I previously wrote in that arm's own
  comment that effects looked *sub*-additive and the stack was "a test, not a
  prediction". The sub-additive reading was wrong — it compared v2's triple
  against the *prospective* single pairs (`invariant`, `prior`), which are
  different pairs. Measured against its **own** pairs, the set is super-additive.
  The stack is still a test, but now the prior points up rather than down.

## Honest limits

- **One seed.** Replication at 303 is not run for the single pairs.
- **v2's windows are the crystal's own distances** — an oracle. Additivity is
  established for oracle demands; whether prospective demands also compose
  super-additively is exactly what `g63_stack6` measures.
- The super-additive *margin* under robust estimators (~0.17 Å) is smaller than
  the n=10 noise on a single arm, so **only the ordering is established, not
  the size of the excess.**
