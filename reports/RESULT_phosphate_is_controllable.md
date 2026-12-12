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
**Every contrast below has since been replicated at seed 303** — see
"Replication" at the end: every significant effect is significant at both
seeds, every null is null at both, and no arm mean moves by more than 0.11 Å.

| contrast | ΔP (Å) | exact p | Holm |
|---|---:|---:|---:|
| `v2` − `free_s202` — the restraint works | **−1.215** | 1.08e-05 | **1.1e-04** |
| `wide` − `null` — min_distance alone | **−0.821** | 1.08e-05 | **9.7e-05** |
| `v2` − `sham` — **CONTENT at matched tokenization** | **−0.778** | 3.46e-04 | **0.0028** |
| `v2` − `wide` — does the *right* number matter? | −0.265 | 0.134 | 0.94 |
| `null` − `free_s202` — presence + tokenization | −0.129 | 0.471 | 1.0 |
| peptide Cα, `v2` − `free_s202` | −0.106 | 0.577 | 1.0 |

**Multiplicity, done honestly.** These five contrasts were chosen *after*
seeing the arm means, so the defensible family is all ten pairwise × both
metrics. Over that family of 20, the survivors are `wide`−`free`, `v2`−`free`,
`wide`−`null`, `v2`−`null` (all 2.2e-04), `wide`−`sham` (3.5e-04) and
**`v2`−`sham` at 0.0052**. No verdict changes; the three claims below all
survive. `score_restraint_v2.py --all-pairs` prints it.

The corrected `null`−`free` of **−0.129 Å, p=0.47** now agrees exactly with the
figure `RESULT_conditioning_content.md` already published from job 3672965 —
the independent check that the right baseline is finally being used.

### 1. The restraint removes 42% of the phosphate's position error — but 42% is a mixture, not a description

2.874 → 1.659 Å, Holm p = 1.08e-04, **95% bootstrap CI on the percentage
[31%, 54%]**. Quote it as **42% [31–54]**, never as "42%".

**And the mean describes no sample — but the clean two-mode story I first
wrote here did not replicate, so here is the version that did.** `v2`'s sd is
0.487 Å against `wide`'s 0.152. Seed 202 looked cleanly bimodal in how far
each sample got toward the Arg62 demand; seed 303 is a smooth continuum:

```
window demanded:   2.2 -- 3.2
v2  (seed 202):    2.036 | 4.249 4.636 4.723 4.814 4.950 5.040 | 6.714 6.760 6.851
v2  (seed 303):    4.788 4.846 4.943 5.438 5.809 6.191 6.318 6.334 6.627 6.768
wide (seed 202):   6.571 6.699 6.750 6.805 6.805 6.816 6.833 6.840 6.844 6.844
free (seed 202):   5.228 5.252 5.411 5.436 5.453 5.759 6.024 6.278 6.970 7.122
```

At seed 202 the gap is at 5.04/6.71 and the split is 7/3; at seed 303 there is
no gap and the same 6.0 Å cut gives 5/5. `corr(pos_P, realized distance)` is
+0.981 at 202 but +0.683 at 303. **So the "7 of 10 engage" framing was a
one-seed artifact and I am withdrawing it** — it was in this file for about
twenty minutes, on the strength of seed 202 alone, before 3673605 read out.

What replicates, and it is a sharper claim than the mixture:

1. **The restraint is essentially never satisfied.** The window is 2.2–3.2 Å.
   Across both seeds, **1 of 20 samples** reached it (2.036 Å); the other 19
   sit at 4.2–6.9 Å, i.e. 1–4 Å outside the demand. And yet the phosphate still
   moves 1.08–1.22 Å closer to the deposit, p=1.08e-05 at both seeds.
2. **The heterogeneity is real and specific to a satisfiable-looking demand.**
   sd of the realized distance is 1.378 (202) and 0.716 (303) in `v2`, against
   **0.083 and 0.104** in `wide` — a 7–17× ratio. `wide`'s demand is
   unviolatable so every sample "complies" identically; `v2`'s is a real ask
   and lands differently in every draw.
3. **The correlation is partly definitional**, which is why I will not lean on
   it. `pos_P` measures distance from the crystal's phosphorus, and the crystal
   puts that phosphorus 3.33 Å from Arg62 NH1, so a prediction nearer Arg62 NH1
   is nearer the answer close to by construction. The same correlation is
   **+0.879 in the unrestrained arm**, which no restraint can explain.

Together with the floor finding below — no `free` or `null` pose came within a
factor of 2.4 of the 2.0 Å floor — point 1 is the mechanism: **this channel
improves the answer without its demand being met.** That is what additive
learned conditioning looks like, and it is not what the restraint's wording
implies. It also means "how often is the restraint satisfied" is the wrong
question to ask of it.

### 2. It is the CONTENT of the demand, not its presence

`v2` − `sham` = **−0.778 Å, Holm 0.0028** (0.0052 over the 20-test family),
with the same three atom pairs and the same token count in both arms. **This is
the strongest claim in the report**: both arms come from the *same job*, the
same seed and the same token count, so nothing but the numbers in the window
differs.

Presence alone shows no effect: `null` − `free_s202` = −0.129 Å, p = 0.471.
**That is a failure to reject, not an equivalence**, and it must not be called
a clean null: 95% CI **[−0.455, +0.204]**, and power at n=10/10 with the pooled
sd of 0.398 is **19% for a true 0.2 Å effect and 29% for 0.265 Å**. The CI
still admits an effect half the size of the content effect. The correct
statement is *no presence effect detected, with power too low to exclude a
modest one.*

Note also that `sham` is **not** a wrong-information control, as I had assumed.
Its demand is wrong by a mean of 3.502 Å — and `free`'s own realized distances
are wrong by a mean of 3.513 Å. **`sham` is an equally-wrong-information
control**, so `sham ≈ free` is expected rather than surprising, and the earlier
version of this file called it "unexplained" when it is not. This does not
touch `wide`−`null` (which never involves `sham`), but it does mean the ladder
`free → null → sham → wide → v2` is not a dose-response: its bottom rungs are
the same rung. This is the controlled version of a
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
- `sham` sits *better* than `free`. This is **explained** (see §2): its demand
  is wrong by as much as `free`'s own geometry already was, so it is an
  equally-wrong control, not a wrong one.
- **The `min_distance` floor was never geometrically binding.** The closest any
  `free` or `null` pose came to the 2.0 Å floor is **4.85 Å** — unviolatable by
  a factor of 2.4. So the 0.821 Å response to `min_distance` is a response to
  *a number in an embedding*, not to a geometric constraint. That is consistent
  with the channel being additive learned conditioning, and it means the
  "satisfiable floor" language must not imply a mechanical one.
- **The anchors the restraint names are themselves ~3 Å wrong**, and the
  guanidinium it names is ~5 Å wrong. See
  `RESULT_the_anchors_are_wrong_too.md`. Which of the three pairs carries the
  effect is not identifiable here; job 3673665 runs them one at a time.

## The framing, which must not be overstated

**The restraints are the crystal's own distances.** This is therefore a
**controllability result and an upper bound, not a predictor**: it establishes
that the phosphate's position is reachable through the conditioning channel
when the information is supplied, and it measures how much of the error is
removable that way — **42%**. It says nothing whatever about where to obtain
those distances without already having the answer.

### The knowledge-based arm has now run, and it is NOT the gap-closer I claimed

An earlier version of this section said a demand built from Zhao et al.'s
published Arg62 contact "uses published prior knowledge and no answer" and that
if it kept most of the 42% "the controllability result becomes a method."
**Both halves were wrong**, and the arm has since run (job 3673604, seed 202,
`use_msa=true`, `N_msa 12424`, n=10):

| arm | demand | P error (Å) | vs `free_s202` | exact p |
|---|---|---:|---:|---:|
| `g63_free_s202` | none | 2.874 | — | — |
| `g63_prior_sham` | P–Arg62 NH1, 7.8–8.3 | 2.815 | −0.059 | — |
| **`g63_prior`** | **P–Arg62 NH1, 3.8–4.3** | **2.446** | **−0.428** | **0.021** |
| `g63_tri_v2` | the crystal's own three pairs | 1.659 | −1.215 | 1.1e-05 |

So a published, textbook-distance, single-pair demand **does** help —
−0.428 Å, p=0.021 — and it is **content, not presence**: against its own sham
at the same pair and token count, −0.369 Å, p=0.027. But the oracle buys
**another −0.787 Å** (p=3.0e-04) on top of it. The knowledge-based restraint
recovers roughly a third of what the crystal-derived one does.

**It replicates at an independent seed** (job 3673606, seed 303, `use_msa=true`,
`N_msa 12424`, n=10) — the first contrast in this project to be shown
seed-robust rather than merely seed-labelled:

| arm | seed 202 | seed 303 |
|---|---:|---:|
| `g63_prior` | 2.446 ± 0.290 | 2.469 ± 0.137 |
| `g63_prior_sham` | 2.815 ± 0.355 | 2.850 ± 0.265 |
| **content effect** | **−0.369, p=0.027** | **−0.381, p=0.00067** |

The arm means move by 0.02–0.04 Å between seeds — smaller than the 0.149 Å
seed effect measured on the unrestrained arm, so the restrained arms are the
*more* stable ones. Both contrasts are within their own seed and come from a
single job each, so neither can carry the cross-seed error.

**And it is not prospective.** The Arg62 NH1 contact is a **singleton across
this family**: P–Arg62 NH1 is 3.334 Å in 7DYN but **6.753 Å in 7CIR** and
**6.187 Å in 7CIS** — the latter despite sharing 7DYN's di-phosphorylated
state. A demand built on it is true of one deposit and wrong by ~3 Å in its two
siblings, so naming Arg62 NH1 *is* partly naming this deposit's answer. See
`RESULT_the_prior_is_state_dependent.md`.

### What a genuinely prospective demand looks like, and it is running

The named-atom pair fails across the family because *which* guanidinium
nitrogen pairs with *which* phosphate oxygen is exactly what varies (7DYN
NH1–O3P, 7CIR NH2–O1P, 7CIS NH2–O2P). All three deposits **do** make a
guanidinium-N to phosphate-O salt bridge, at 2.70–3.56 Å; only the labels move.
Restraining the *centroids* captures what the labelled pair destroys:

| pair | 7DYN | 7CIR | 7CIS | EPR family | spread |
|---|---:|---:|---:|---:|---:|
| P — Arg62 NH1 *(the `g63_prior` demand)* | 3.334 | 6.753 | 6.187 | 6.18–6.24 | **3.42** |
| **pep4 OG — Arg62 CZ** | 5.001 | 5.431 | 5.106 | 4.48–4.51 | **0.94** |

The EPR column is 7RZJ/7S8A/7S8E — **a different peptide (EPRSPSHSM), a
different family and a different scaffold** — so the pair choice is held out,
and it is 3.6× tighter than the pair now in use. `g63_invariant` demands
4.3–5.5 Å on it, a window derived from the family range rather than from this
deposit's measurement, with a +4 Å sham. **Jobs 3673657/3673658, seeds 202 and
303.**

Honest limits on that arm, stated before it reads out: n=4 independent
deposits; the pair was selected by searching seven candidates on the Zhao
family, so the *choice* is held out but the *value* only partly — the two
families sit 0.69 Å apart, which is why the window is wide; and both families
happen to carry ARG at position 62, so this is not yet a rule for an allele
that does not.

## Replication at an independent seed

Job 3673605, seed 303, `use_msa=true`, `N_msa 12424` verified in the log before
scoring, n=10 per arm, all five arms in one job. Nothing was changed but the
seed. **This is the first time this project has shown a restraint result to be
seed-robust rather than merely seed-labelled.**

| arm | seed 202 | seed 303 | Δ |
|---|---:|---:|---:|
| `g63_free` | 2.874 ± 0.409 | 2.849 ± 0.272 | 0.025 |
| `g63_tri_v2_null` | 2.745 ± 0.342 | 2.781 ± 0.288 | 0.036 |
| `g63_tri_v2_sham` | 2.437 ± 0.257 | 2.460 ± 0.205 | 0.023 |
| `g63_tri_v2_wide` | 1.924 ± 0.152 | 1.901 ± 0.129 | 0.023 |
| `g63_tri_v2` | 1.659 ± 0.487 | 1.771 ± 0.513 | 0.112 |

| contrast | seed 202 | seed 303 | verdict |
|---|---|---|---|
| `v2` − `free` — **the headline** | −1.215, p=1.08e-05 | −1.079, p=1.08e-05 | **replicates** |
| `wide` − `null` — `min_distance` | −0.821, p=1.08e-05 | −0.880, p=1.08e-05 | **replicates** |
| `v2` − `sham` — **CONTENT** | −0.778, p=3.46e-04 | −0.689, p=5.41e-05 | **replicates** |
| `v2` − `wide` | −0.265, p=0.134 | −0.131, p=0.567 | n.s. at both |
| `null` − `free` — presence | −0.129, p=0.471 | −0.068, p=0.611 | n.s. at both |

**Headline: 42.3% of the error removed at seed 202, 37.9% at seed 303** — so
quote it as **about 40%**, or 38–42% across the two seeds, which sits inside
the [31–54] bootstrap interval from seed 202 alone.

The one thing that did **not** replicate is the two-mode compliance structure
discussed in §1, which was visible at seed 202 and absent at seed 303. It is
withdrawn there.

## Reproduce

```
.venv/bin/python -I scripts/score_restraint_v2.py --self-test
.venv/bin/python -I scripts/score_restraint_v2.py \
    --root ~/work/ls6-pull/protenix_v2 --crystal ~/work/structures/7dyn.cif
```
