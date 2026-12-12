# RETRACTED 2026-12-12 (same day as the rewrite) — DO NOT PRESENT

An independent audit reproduced **every number in this file to 2 decimal places**
and refuted the conclusion anyway, on four independent grounds. The arithmetic was
never the problem.

**1. The "canonical phospho conformation" has no referent of its own — it is
generic PPII.** (−64.1, +148.2) lies **11.3° from textbook PPII** (−75, +145) and
**10.3° from the circular mean of all 57 peptide residues** in these 8 structures,
**84.2%** of which sit within 20° of it. And
`cos(crystal→canonical, crystal→PPII) = 0.9982`: "toward phospho-canonical" and
"toward PPII" are the same direction, so **this experiment has zero power to
separate them.**

**2. The headline IS the median outcome of the null it should have been tested
against.** Drawing the error direction from the observed peptide-residue
distribution: **cos ≥ 0.988 occurs in 89.5% of draws**, and the median
fraction-of-gap-closed is **0.279 — against the 0.275 this file reports as a
result** (P(frac ≥ 0.275) = 91.2%). Against a *uniform* null it would have been a
1-in-20 event (p = 0.049); uniform was the wrong null, because from (−131, +25)
the entire populated β/PPII band lies up-and-right, so almost any non-α error
scores a high cosine.

**3. The 0.988 is an averaging artefact over a bimodal distribution.** `prune` P4
ψ over 20 samples has **Mardia sd 46.2°, R = 0.722** — and `scripts/backbone.py`'s
own docstring says to check R before quoting a circular mean, because "a low R
means the mean sits where no sample is". Values run −32° to +115° in two clusters
and the quoted +56.2 sits in the **sparse gap between them**. Per-sample cosines:
mean **0.638**, min **−0.466**, only **6/20** within 8.9° of parallel and **4/20
pointing away**. Bootstrap CI on the mean-based cosine **[0.728, 1.000] = 0.4° to
43.3° from parallel**. "8.9° from parallel" has no precision at n=20. (At n=200 the
central value is stable — cos 0.987 — but per-sample mean cos is 0.503 with
25/200 within 8.9°, so the heterogeneity is real, not a small-sample effect.)

**4. The mechanism fails at the only other site available to test it.** P6 crystal
is 17.6° from canonical and the **P6 prediction is 18.1° from canonical** — the
model does not pull P6 toward canonical, it moves it sideways:
`cos(P6 error, P6 crystal→canonical) = 0.353`, i.e. **69.3° off**. This file cited
P6 as support by conflating "already near canonical and predicted well" with
"pulled toward canonical". Across the whole peptide only P4 shows alignment, and
only because P4 is the one position with a large gap (140° vs 7–51° elsewhere).

**5. The pre-proline confound is total, not partial.** In all 7 EPR deposits
residue 4 is followed by PRO5, **and 7DYN's P6 is also pre-proline** (SEP6–PRO7).
7DYN's P4 is followed by ARG5. So **all 8 points in or near the canonical cluster
are pre-proline and the single point outside it is the single non-pre-proline
phosphosite** — pre-Pro status and canonical-vs-outlier are 100% collinear across
the entire dataset. No contrast in these data can separate them. (The audit did
refute the narrower hypothesis that pre-Pro *alone* produces the canonical value:
the circular mean of all 161 pre-Pro residues here is (−117.5, +137.2), 54.5°
away.)

**What survives, and is all that may be said:** *the model places 7DYN's P4 in the
generic extended-peptide region instead of the unusual kink the crystal shows,
while getting P6 — which already sits in that region — right.* Descriptive, true,
not a mechanism, and **it says nothing about phosphorylation.**

Independently verified as sound: the sign convention (7DYN α1 helix gives
(−62.5, −41.7) vs textbook (−63, −42)), and that the P4 kink is real rather than
poorly modelled (backbone B 32.99 = 1.18× structure mean, occupancy 1.0, no
altloc).

---

# The P4 error is prior reversion: the model pulls an outlier kink toward canonical

2026-12-12, **rewritten the same day after an independent audit inverted the
original conclusion.** Zero GPU; crystals plus already-computed predictions.
Code: `scripts/backbone.py`.

> **What this file claimed first, and why it was wrong.** It reported that P4 φ
> is conserved across seven EPR crystals (Mardia sd 4.7°) regardless of P4
> chemistry, and concluded that Boltz-1's +23.9° φ error at 7DYN's P4 is
> therefore "an error nature does not make". **Both halves failed.** The
> conservation claim rests on six copies of one crystal lattice against a 1–2°
> reproducibility floor, and the error turns out to point almost exactly *at*
> nature's usual conformation for that position. The corrected result below is
> stronger than the one withdrawn.

## The finding

In (φ, ψ) space, all measured independently:

| | φ | ψ |
|---|---:|---:|
| 7DYN P4 (SEP), crystal | **−131.2** | **+25.0** |
| 7DYN P4, `prune` prediction | −107.3 | +56.2 |
| **EPR canonical** (7-deposit circular mean) | **−64.1** | **+148.2** |
| 7DYN **P6** (SEP), crystal | −64.8 | +130.6 |

- The model's error vector is **(+23.9, +31.2)**.
- The crystal → canonical vector is **(+67.1, +123.2)**.
- **cos between them = 0.988 — they are 8.9° from parallel.** The error closes
  **27.5%** of the gap, cutting the distance to canonical from 140.2° to 101.6°.
- **7DYN's own other phosphoserine, P6, already sits in the canonical cluster**
  (17.6° from the mean, against P4's 140.3°) — and P6 is the site the model
  predicts *well* (φ error −12.5°).

**Reading:** the canonical phosphoserine backbone at this position is
≈(−64°, +148°). 7DYN's P4 is an unusual kink — the only peptide position in the
bridge region of the Ramachandran plot, every other position having ψ between
+124° and +165°. The model has learned the canonical conformation and applies
it, reverting the outlier toward the mean along almost exactly the right line.

**This is a mechanism, and it is more tractable than a random backbone error.**
It predicts that the model will do well wherever the phosphosite adopts the
common conformation (as 7DYN's P6 does) and fail specifically on the exceptions
— which is a testable statement about *which* records will fail, not merely that
they do.

## What the seven crystals do and do not support

**They do** establish the canonical conformation: φ −64.1, ψ +148.2, across
SER ×2, SEP ×3, E7P and OSE at the same position of one scaffold.

**They do not** support "phosphorylation does not reposition the P4 backbone in
real structures", which this file previously claimed. Four reasons, each measured:

- **Six of the seven are one crystal form.** 7RZD, 7RZJ, 7S79, 7S7D, 7S8E, 7S8F
  are all **P 4₁2₁2** with cells matching to <1% (65.3–65.9 × 238.1–238.9 Å);
  only **7S8A** is a different lattice (**I 2₁3**, 147.8 Å cubic). One depositor,
  a three-week window. "Seven crystals" is one form sampled six times plus one.
  *The one point of comfort:* the independent lattice (7S8A, φ −69.1°) lands
  within 5° of the mean.
- **4.7° is loose, not tight.** The deposit-to-deposit reproducibility floor in
  this crystal form is **1.0–1.2°** (PRO2 1.0, ARG3 1.2). P4 is **~4× looser
  than the floor.** And the scaffold is not uniformly rigid: position 6 (SER,
  chemically invariant across all seven) swings **61.6°** in the same set.
- **The chemistry comparison is n=2 vs n=3 and null.** SER {−58.3, −65.7} vs
  SEP {−66.6, −69.1, −60.2}; SEP's mean is 3.3° more negative; **exact
  permutation p = 0.50** (5 of 10 arrangements). "The chemistries interleave
  completely" was an eyeball on two SER values. **A 10° effect would be
  undetectable here.**
- **Pre-proline confound.** In `EPRSPSHSM`, P4 is immediately followed by
  **PRO**, which restricts the preceding residue's Ramachandran. In 7DYN, P4 is
  followed by ARG. So part of the EPR scaffold's tightness at P4 may be enforced
  by a neighbour 7DYN does not have — an independent reason the conditional
  statement does not transfer.

The defensible bound is that **any P4 chemistry effect on φ is ≲12° and is not
demonstrably larger than noise** in this set.

## Not claimed

- The reversion analysis is **n=1 record** (7DYN) against a canonical
  conformation estimated from **one crystal form**. That the error is 8.9° from
  parallel with the gap is exact arithmetic on measured angles, but a single
  record cannot establish that prior reversion is the general mechanism.
- Two of the three SEP records (7RZJ, 7S8E) carry a **minor backbone conformer
  at the P4 Cα** (occupancies 0.80/0.20 and 0.70/0.30). The minor conformer's φ
  differs by only 2.2° and 3.5°, so nothing here turns on it — but it was
  undisclosed in the withdrawn version.
- No P4 in the set is poorly determined (backbone B/mean B 1.00–1.34), so the
  unweighted treatment is harmless here.
- Not re-audited after this rewrite.
