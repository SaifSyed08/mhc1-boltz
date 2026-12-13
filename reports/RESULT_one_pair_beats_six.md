# More prior knowledge is worse: one conserved pair beats six, reproducibly

Pre-registered expectation, committed before the jobs ran: because `v2` was
**super-additive** against its own single pairs, six family-conserved pairs
applied together should compose and beat the single best one. **Refuted at both
seeds.** Jobs 3673747/3673748, `N_msa 12424` and the seed verified in both logs,
n=10 per arm, position metric in the groove-180 frame.

## The result

| arm | n | seed | P error (Å) | pepCα |
|---|---:|---:|---:|---:|
| `g63_free_s202` | 10 | 202 | 2.874 ± 0.409 | 0.758 |
| **`g63_invariant`** (1 pair) | 10 | 202 | **2.338 ± 0.284** | 0.830 |
| `g63_stack6` (6 pairs) | 10 | 202 | 2.895 ± 0.287 | 0.906 |
| `g63_stack6_sham` | 10 | 202 | 2.812 ± 0.324 | 0.790 |
| `g63_free_s303` | 10 | 303 | 2.849 ± 0.272 | 0.997 |
| **`g63_invariant_s303`** | 10 | 303 | **2.304 ± 0.089** | 0.984 |
| `g63_stack6_s303` | 10 | 303 | 2.836 ± 0.276 | 1.160 |
| `g63_stack6_sham_s303` | 10 | 303 | 2.851 ± 0.291 | 0.982 |

| contrast | seed 202 | seed 303 |
|---|---|---|
| `stack6` − `free` | +0.021, p=0.90 | −0.013, p=0.92 |
| `stack6` − its own sham | +0.083, p=0.57 | −0.015, p=0.91 |
| **`stack6` − `invariant`** | **+0.557, p=8.3e-04** | **+0.532, p=3.2e-05** |
| `invariant` − `free` (reference) | −0.536, p=0.0056 | −0.545, p=3.2e-05 |

**Adding five more correct, family-conserved pairs to the one that works
destroys the effect completely.** The stack is statistically
indistinguishable from doing nothing *and* from its own sham, and it is
**significantly worse than the single pair at both seeds**. The backbone also
degrades (pepCα 0.758→0.906 and 0.997→1.160), so this is over-constraining, not
noise.

## What this means

The five added pairs are ones the model **already satisfies** (0.01–0.30 Å).
They were included precisely because I had retracted my "vacuity ceiling" after
`g63_invariant` — a pair the model also already satisfied — turned out to be the
best single restraint. That retraction was correct about `invariant`, but this
result recovers the vacuity intuition in a sharper and more useful form:

> **A demand the model already meets does not merely fail to help. Added
> alongside one that works, it DILUTES it to zero.**

This fits the channel's established character — it responds to the *content* of
the numbers rather than to satisfying them. Content that is redundant is still
content, and it competes. The practical rule is the opposite of "add all the
prior knowledge you have":

**Pick one well-chosen conserved pair. Do not stack.**

## As percentages — and the caveat that matters more than the headline

`scripts/score_percent_reduction.py`, bootstrap 95% CI, n=10 per arm:

| metric | arm | seed 202 | seed 303 |
|---|---|---|---|
| **phosphorus error** | `invariant` (1 pair) | **+18.7% [+8.4, +27.1]** | **+19.1% [+13.9, +24.2]** |
| | `stack6` (6 pairs) | −0.7% [−12.4, +9.2] | +0.5% [−8.1, +8.7] |
| | `tri_v2` (ORACLE) | +42.3% [+30.3, +53.9] | — |
| **peptide Cα RMSD** | `invariant` | −9.5% [−75.1, +30.5] | +1.4% [−75.0, +44.2] |
| *(the GOAL metric)* | `stack6` | −19.6% [−89.7, +25.2] | −16.3% [−97.8, +28.9] |
| | `tri_v2` (ORACLE) | +14.0% [−37.1, +44.6] | — |

**Every restraint result in this project is a reduction in ONE ATOM's error and
a null on the metric `GOAL.md` is written against.** On peptide Cα RMSD nothing
reaches significance — not the single pair, not the stack, not even the oracle
— and the CIs are so wide (±75–98%) that no claim either way is supported at
n=10.

So the honest phrasing is: **"about 19% of the phosphate's position error, at
no measurable cost or benefit to the peptide backbone."** Not "19% of the
error". The project's bar is median peptide Cα RMSD ≤ 0.66 Å, currently 0.728,
and **none of this moves it.**

## What the deposits say, and where my first reading of them was wrong

Looking at the molecules directly (prompted by Saif) found the best-motivated
single pair so far — and two errors in my own explanation of it.

**The contact census.** Every polar atom within 3.6 Å of a P4 phosphate oxygen,
all six deposits: **17 of 28 contacts are WATER (60.7%)**. All six entries have
waters modelled (263–533 each) and the per-deposit water share runs 1/4 to 4/5,
so no single entry drives it. The conserved *protein* partner is **Arg62 in 6/6**
— via NH2 in five, NH1 in 7DYN.

**P–CZ is the tightest family target.** Ranges over the six deposits:

| target | range |
|---|---:|
| P–NH1 — what `g63_prior` restrained | **3.419 Å** |
| P–NH2 | 1.534 Å |
| P–nearer NH | 1.223 Å |
| **P–CZ** | **1.187 Å** |

### Two corrections to my own reasoning

1. **I named the wrong flip axis.** I wrote that 180° about **CD–NE** swaps the
   NH1/NH2 labels. It does not: measured, that leaves NH1→NH2 at **3.718–3.790 Å**
   and moves CZ by 2.17–2.24 Å. The real swap is 180° about **NE–CZ** —
   residual **0.026–0.060 Å**, CZ shift **exactly 0.000**. As first written, my
   sentence contradicted the flip-invariance claim it was supporting.
2. **7DYN is NOT "deposited flipped" — it is a genuine outlier.** Its Arg62 is a
   different *rotamer* (chi1–4 134.9/68.2/−123.6/−113.1 vs ~−177/165/171/96 in
   7CIR and 7CIS), its Arg62 CZ is **4.673 Å** from 7CIS's after groove-180
   superposition (7CIR: 0.261 Å), and its own P4 phosphorus is **3.452 Å**
   displaced (7CIR: 0.816 Å). Relabelling does not reconcile it: NH1→NH2 is
   still 3.952 Å off.

So the motivation for CZ is **empirical, not a symmetry argument**: CZ simply
carries no NH1/NH2 label and happens to be tightest. And the deeper point is
one I had not seen — **the record this whole project targets is the structural
outlier of its own family**, in both the receptor rotamer and the phosphate
position. That alone bounds how much any family-derived restraint can transfer.

### Pre-registered before readout: `g63_czsym` is near-vacuous

`g63_czsym` (P–Arg62 CZ, 4.3–5.8) is submitted as 3674331/3674332. The free
model's P–CZ is 4.305–5.462 (s202) and 4.291–5.432 (s303), so **19 of 20 free
samples are already inside the window.** P's *position* is wrong by 2.874 Å; its
*distance to CZ* is not. Recorded now, before scoring: if the channel acts on
content rather than satisfaction — as `g63_invariant` suggested, itself already
satisfied to 0.296 Å — this arm should still move the phosphate. If it does
nothing, then `invariant` worked for a reason other than the one I have given.

## The water CAUSAL story is withdrawn. Saif refuted it, and so did my own test.

I was going to present "61% of the phosphate's contacts are water, and the
model has no explicit water, therefore the phosphate fails". **Saif's objection
kills it in one line: water is missing for EVERY residue in EVERY prediction, so
absence of water cannot explain a failure that is specific to the phosphate.**

The specificity is in my own data:

| | model error |
|---|---|
| ordinary SER chi1 (n=64) | **+0.026 Å** — essentially perfect |
| ordinary THR chi1 (n=81) | **+0.011 Å** |
| ordinary 9-mer peptides | median Cα **0.728 Å** |
| **phospho-SER at P4** | **2.874 Å** |

Every one of those was predicted with no explicit water. Only the phosphate
breaks. A cause that is present everywhere cannot explain an effect that is
present in one place.

### And my pre-registered test failed too

The water-compensation story predicts the model should **over-pack** the
phosphate against protein, substituting protein contacts for the missing water
cage. Pre-registered as: predicted min-distance SHORTER than crystal, MORE
contacts. `scripts/score_water_substitution.py`:

| | min to protein polar | contacts < 3.6 Å |
|---|---:|---:|
| **crystal 7DYN** | **2.698** | **5** |
| `g63_free_s202` (n=10) | 3.038 ± 0.324 | **2.0 ± 0.9** |
| `g63_free_s303` (n=10) | 2.929 ± 0.357 | **1.9 ± 1.7** |
| `g63_invariant` | 2.829 ± 0.124 | 2.8 ± 0.6 |
| `g63_tri_v2` (oracle) | 2.230 ± 0.362 | 5.2 ± 1.9 |

**Refuted.** The model places the phosphate *farther* from protein with *fewer
than half* the crystal's contacts. It does not substitute — it leaves the group
**under-coordinated**, parked where it touches almost nothing.

### What the evidence actually supports

Not solvation. **Scarcity.** Ordinary serine is everywhere in training and the
model places it perfectly; phospho-serine is rare (7 of 99 validation records)
and the model has no learned preference for where it goes. So it falls back on a
bland default — which is exactly why the error is *deterministic* (Arg62
guanidinium 4.80 ± **0.076** Å over 20 samples, two seeds) and why 0 of 200
samples are good: there is no distribution to sample from, just one default.

The 61% water census stays as a **fact about the molecule** and a reason the
phosphate is hard to learn implicitly. It is **not** the cause of the failure,
and it will not be presented as one.

## `g63_czsym`: the pre-registered prediction is CONFIRMED, and the mechanism replicates a third time

Job 3674331, `N_msa 12424` and `seed:202` verified, n=10. The prediction was
committed in 5780be2 **before** the job ran.

| arm | n | P error (Å) |
|---|---:|---:|
| `g63_free_s202` | 10 | 2.874 ± 0.409 |
| **`g63_czsym`** | 10 | **2.458 ± 0.299** |
| `g63_czsym_sham` | 10 | 2.841 ± 0.351 |
| `g63_invariant` | 10 | 2.338 ± 0.284 |

| contrast | Δ | exact p |
|---|---:|---:|
| **`czsym` − `free`** | **−0.417** | **0.026** |
| **`czsym` − its own sham** (content) | **−0.383** | **0.023** |
| `czsym` − `invariant` | +0.119 | 0.40 (indistinguishable) |

**It works, by content, despite being near-vacuous** — which is what was
predicted. As a percentage: **+14.5% of the phosphorus error**, and a null on
peptide Cα as always.

### The third independent replication of the strangest result here

Realized `P — Arg62 CZ` (demand 4.3–5.8, crystal 4.467):

| arm | realized | inside the window |
|---|---:|---:|
| `g63_free_s202` | 4.771 ± 0.376 | **10/10** |
| `g63_czsym` | 4.197 ± 0.127 | **2/10** |
| `g63_czsym_sham` | 4.682 ± 0.198 | 10/10 |

**The free model satisfied the demand completely. The restrained arm LEFT the
window** — moving away from the crystal value too — **and the phosphate got
0.42 Å better.** That is now three independent demonstrations of the same thing:

| arm | demand met? | phosphate |
|---|---|---|
| `g63_tri_v2` | 1 of 20 samples reached the window | −1.08 to −1.22 Å |
| `g63_invariant` | free already inside; restrained left it (4.705→3.836) | −0.54 Å |
| `g63_czsym` | free 10/10 inside; restrained 2/10 (4.771→4.197) | −0.42 Å |

So the channel is **not a geometric constraint**. It is a learned conditioning
signal whose *content* matters and whose *satisfaction is irrelevant, or even
anti-correlated*. Stating a distance that is already true still changes the
answer; stating a false one (the sham) does not.

### It replicates at seed 303

Job 3674332, `N_msa 12424` / `seed:303` verified, n=10.

| contrast | Δ | exact p |
|---|---:|---:|
| `czsym` − `free` | **−0.425** | **1.5e-4** |
| `czsym` − its sham | **−0.461** | **5.4e-5** |
| `czsym` − `invariant` | +0.120 | 0.013 |

Realized P–CZ: free **4.737 (9/10 inside)** → czsym **4.110 (1/10 inside)**. The
mechanism replicates exactly — the arm leaves a window the free model was
already satisfying, and the phosphate improves 0.43 Å.

So `czsym` is **two-seed, content-driven, and consistent**: −0.417 / −0.425 Å.

**What did NOT happen:** `czsym` does not beat `invariant`. P–CZ and OG–CZ give
the same ~0.4–0.5 Å, so the tighter family range did not buy anything — and at seed 303 `invariant` is
significantly *better* (p=0.013), while at seed 202 they tie (p=0.40). The
honest reading is that **`czsym` never beats `invariant` at either seed**, and the
"pick the tightest conserved pair" rule is not supported beyond "pick one
symmetric-target pair".

## Honest limits

- Six pairs at one spacing is a single point on a curve. I have not tested two,
  three or four pairs, so the dilution threshold is unknown.
- `v2`'s super-additivity (three pairs, oracle windows) and this
  sub-additivity-to-zero (six pairs, family windows) are not directly
  comparable: different pairs, different window provenance. Both stand as
  measured; the composition rule is **not** established in general.
- `stack6` also adds more constraint tokens than `invariant`. The sham controls
  token count *within* the stack, but the stack-vs-invariant contrast does not,
  so dilution and token count are not separated here.
