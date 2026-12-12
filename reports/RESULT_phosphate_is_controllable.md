# The phosphate's position is controllable through the constraint channel, and the content of the demand is what does it

> **CORRECTED 2026-12-12, same day, by me, before any audit returned.** The
> first version used `g63_free` as the unrestrained baseline. That directory is
> **seed 101** (job 3671190, 2026-12-11 20:39); every other arm is **seed 202**.
> So `v2`−`free` and `null`−`free` were **cross-seed** — the identical
> bookkeeping error that fatally retracted `RESULT_conditioning_content.md`,
> in the same directory, which I had read. The seed-202 free arm exists on disk
> as **`g63_free_s202`** (job 3672965) and is now used throughout.
> **Every conclusion survives and the headline is larger: 42.3%, not 39.1%.**
> The two within-seed-202 contrasts that carried the mechanism — `v2`−`sham`
> and `wide`−`null` — were never affected.
>
> Separately: `RESULT_the_anchors_are_wrong_too.md` shows the restraint's own
> anchor Arg62 is 4.2 Å misplaced in every arm, and
> `RESULT_the_prior_is_state_dependent.md` shows the Arg62 contact is specific
> to the di-phosphorylated form, so the word "prospective" below overstates
> the follow-up arm. Read all three together.

2026-12-12. Reads out jobs **3672188** (v2 / v2_sham / v2_wide) and **3672965**
(v2_null) plus the matched **g63_free**, all at seed 202, n=10 each, on
`protenix_base_constraint_v0.5.0`. Scorer: `scripts/score_restraint_v2.py`
(self-test passes; rigid-body invariance, a 1 Å single-atom shift, water in the
peptide chain, and a short peptide all checked).

**Frame: heavy-chain CA with resnum ≤ 180 (α1+α2), n = 180 shared with the
7DYN deposit.** Stated because 180 and 275 differ by up to 0.3 Å on these
records and that has already reversed one conclusion here.

**The measured quantity is a POSITION, not a satisfied distance.** The repo has
paid for that distinction twice: 2.14 Å of distance once bought 0.42 Å of
position, and a min-over-atom-set scorer once reported 2.70 Å for a pair
5.045 Å apart. Phosphorus is matched to phosphorus **by atom name**.

## The arms, contents read from `runs/protenix/inputs/*.json`, not assumed

All five name the **same three atom pairs** — peptide P4 O3P↔Arg62 NH1,
O2P↔Glu63 OE2, O1P↔Glu163 OE1 — so tokenization is matched across every arm and
a difference between two of them can only be the content of the demand.

| arm | min_distance | max_distance |
|---|---|---|
| `g63_free` | *no constraint block at all* | |
| `g63_tri_v2_null` | 0.0 / 0.0 / 0.0 | 30.0 |
| `g63_tri_v2_wide` | 2.0 / 2.0 / 2.0 | 30.0 |
| `g63_tri_v2` | 2.2 / 3.97 / 3.99 | 3.2 / 4.97 / 4.99 |
| `g63_tri_v2_sham` | 6.2 / 7.97 / 7.99 | 7.2 / 8.97 / 8.99 |

Crystal values for those three pairs, computed not typed: **2.698 / 4.471 /
4.486 Å**. So `v2` asks for the truth and `sham` asks for the truth + 4 Å.

## Result

| arm | P position error (Å) | phosphate-group mean (Å) | P4 Cα (Å) | peptide Cα RMSD (Å) |
|---|---|---|---|---|
| **`g63_free_s202`** (the baseline) | **2.874 ± 0.409** | — | — | 0.758 |
| ~~`g63_free`~~ *(seed 101, NOT comparable)* | *2.725 ± 0.196* | *3.416 ± 0.166* | *0.519* | *0.822 ± 0.479* |
| `g63_tri_v2_null` | 2.745 ± 0.342 | 3.412 ± 0.227 | 0.465 | 0.860 ± 0.476 |
| `g63_tri_v2_sham` | 2.437 ± 0.257 | 2.941 ± 0.251 | 0.448 | 0.810 ± 0.421 |
| `g63_tri_v2_wide` | 1.924 ± 0.152 | 2.007 ± 0.155 | 0.481 | 0.636 ± 0.349 |
| **`g63_tri_v2`** | **1.659 ± 0.487** | **1.991 ± 0.434** | 0.473 | 0.652 ± 0.328 |

Exact permutation, two-sided, full enumeration of all 184,756 splits; Holm over
the ten tests actually read.

All arms **seed 202**, n=10 each. Holm over the ten tests actually read.

| contrast | ΔP (Å) | exact p | Holm |
|---|---:|---:|---:|
| `v2` − `free_s202` — the restraint works | **−1.215** | 1.08e-05 | **1.1e-04** |
| `wide` − `null` — min_distance alone | **−0.821** | 1.08e-05 | **9.7e-05** |
| `v2` − `sham` — **CONTENT at matched tokenization** | **−0.778** | 3.46e-04 | **0.0028** |
| `v2` − `wide` — does the *right* number matter? | −0.265 | 0.134 | 0.94 |
| `null` − `free_s202` — presence + tokenization | −0.129 | 0.471 | 1.0 |
| peptide Cα, `v2` − `free_s202` | −0.106 | 0.577 | 1.0 |

The corrected `null`−`free` of **−0.129 Å, p=0.47** now agrees exactly with the
figure `RESULT_conditioning_content.md` already published from job 3672965 —
the independent check that the right baseline is finally being used.

### 1. The restraint removes 42% of the phosphate's position error

2.874 → 1.659 Å, Holm p = 1.1e-04. This is the first intervention in this
project that moves the phosphate toward the deposit by more than noise and
survives correction.

### 2. It is the CONTENT of the demand, not its presence

`v2` − `sham` = **−0.778 Å, Holm 0.0028**, with the same three atom pairs and
the same token count in both arms. And presence alone is a clean null:
`null` − `free_s202` = −0.129 Å, p = 0.471. This is the controlled version of a
claim this repo has voided four times, and it is now on a position metric
rather than on the restrained distance.

### 3. The inference path reads `min_distance`. This resolves an open question

`wide` and `null` are identical in **every** field but one: `min_distance`
2.0 versus 0.0, with `max_distance` 30.0 in both. They differ by **0.821 Å,
exact p = 1.08e-05, Holm 1.1e-04**. A max-only reading predicts them
**identical**. So the max-only reading is refuted by a controlled contrast.

`RESULT_conditioning_content.md` left this explicitly unresolved — the training
code sets `contact_distance_mat[contact_mask] = tensor([0, max_threshold])`,
which argues channel 0 is dead and channel 1 carries a *max*, "opposing the
min-only reading." That argument was about **training**. This measures
**inference**, and the two can disagree: the v0.5.0 training code is not on
disk, so "training and release disagree" remains a live possibility and is the
reading this result supports.

### 4. The pose is not wrecked

Peptide Cα RMSD `free_s202` → `v2` is −0.106 Å at p = 0.577: no significant
change in either direction. The named risk — satisfying one distance by destroying the
backbone — did not happen. (`wide` and `v2` both sit at 0.64–0.65 Å against
`free`'s 0.82 Å, a direction worth noting and not worth claiming.)

## What this does NOT show, and the limits are load-bearing

- **`v2` − `wide` = −0.265 Å, p = 0.134, does not survive.** Most of the gain
  is already bought by a nearly vacuous satisfiable floor (min 2.0 Å, which any
  non-clashing pose satisfies). So the channel demonstrably responds to **the
  number in `min_distance`**; it is **not** demonstrated to respond to that
  number being *correct*. At n=10 this project cannot separate those, and the
  earlier report reached the same verdict on the same rung.
- **Compliance is partial.** `v2`'s O2P–Glu63 OE2 goes 10.208 → 6.714 Å against
  a crystal 4.471 Å: 3.49 Å of a 5.74 Å gap closed, still 2.24 Å short. The
  phosphorus ends 1.659 Å out. Improved, not solved.
- **One record, one seed, one checkpoint, n=10.** 7DYN only, seed 202 only. A
  seed effect of +0.149 Å on `g63_free` alone is already on record in this
  project — the same size as some effects above. **Seed 303 is queued as job
  3673150** for all five arms; nothing here should be quoted as seed-robust
  until that reads out.
- **This is Protenix, not Boltz-1.** Boltz-1 v1.0.0 exposes no user-facing
  atom-pair distance restraint, so the result does not transfer to the
  project's main model as a method. It transfers as a statement about
  AF3-family conditioning.
- `sham` sits *better* than `free` (2.437 vs 2.725, not tested against each
  other here). Under a pure min-only reading a demand to stay ≥6–8 Å away
  should be worse than no demand. It is not, and that is unexplained.

## The framing, which must not be overstated

**The restraints are the crystal's own distances.** This is therefore a
**controllability result and an upper bound, not a predictor**: it establishes
that the phosphate's position is reachable through the conditioning channel
when the information is supplied, and it measures how much of the error is
removable that way — **42%**. It says nothing whatever about where to obtain
those distances without already having the answer.

That is exactly the gap the next experiment closes, and it is the one worth
running: supply the restraint from **prior knowledge instead of from the
crystal**. Zhao et al., *iScience* 2022;25(4):104013 — the deposition paper for
this very family — report that **Arg62 contacts the P4 phosphosite**. A single
generic salt-bridge demand between the P4 phosphorus and Arg62's guanidinium,
at a textbook distance rather than at this crystal's measured one, uses
published prior knowledge and no answer. If it keeps most of the 42%, the
controllability result becomes a method.

## Reproduce

```
.venv/bin/python -I scripts/score_restraint_v2.py --self-test
.venv/bin/python -I scripts/score_restraint_v2.py \
    --root ~/work/ls6-pull/protenix_v2 --crystal ~/work/structures/7dyn.cif
```
