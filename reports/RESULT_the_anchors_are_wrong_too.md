# The phosphate is restrained to anchors the model itself places 3 Å wrong

2026-12-12. Zero GPU — measured from structures already on disk. Qualifies
`RESULT_phosphate_is_controllable.md`, written earlier today, and **retracts an
intermediate claim I formed in the same session** (below).

> **CORRECTED 2026-12-12 after independent audit. Three defects, one of them
> bad.** (1) The table below **could not be reproduced under any of six atom-set
> definitions** — the auditor got 3.219 Å where I had published 4.227 for Arg62,
> and found that my glutamate rows matched an RMS while my arginine row matched
> nothing, i.e. the table was assembled from more than one computation. That is
> the second time this repo has published such a table. It is now recomputed by
> a single committed script, `scripts/score_receptor_anchors.py`, which prints
> its own definition above every table. (2) The frame figure **0.27 Å was the
> 275-CA frame, not groove-180**; groove-180 fits to **0.171 Å**, so the
> backbone/side-chain contrast is *stronger* than I wrote. (3) The "Glu63
> carries the information" reading is **withdrawn** — its only support was the
> seed-101 artifact corrected in f21d7cd, and within seed 202 the data point the
> other way. The qualitative finding — groove backbone right, anchor side chains
> badly wrong, restraint does not move them — survives all three and is
> unchanged.

## The measurement

Side-chain position error of the three groove partners that the `v2` restraint
names, against the 7DYN deposit. All arms **seed 202**, n=10 each.

**The definition, because the first version of this table mixed two.** Frame:
heavy-chain CA with resnum ≤ 180 (α1+α2, the groove), Kabsch over residues
present in both structures — **180 residues, fitting to 0.171 Å**, so what
follows is rotamer error, not fold error. Atoms: side-chain heavy atoms
including CB (ARG: CB CG CD NE CZ NH1 NH2; GLU: CB CG CD OE1 OE2). Statistic:
mean over those atoms of the per-atom distance. Both the mean and the RMS are
given, because conflating them is what broke the first table. Produced by
`scripts/score_receptor_anchors.py`, which refuses to run if a predicted
residue's name differs from the deposit's.

| arm | Arg62 mean | Arg62 RMS | Glu63 mean | Glu163 mean | P4 phosphorus |
|---|---:|---:|---:|---:|---:|
| `g63_free_s202` | **3.201** | 3.743 | 0.500 | 1.742 | 2.874 |
| `g63_tri_v2_null` | **3.162** | 3.703 | 0.425 | 1.614 | 2.745 |
| `g63_tri_v2_sham` | **3.176** | 3.722 | 0.450 | 1.607 | 2.437 |
| `g63_tri_v2_wide` | **3.261** | 3.827 | 0.484 | 1.585 | 1.924 |
| `g63_tri_v2` | **3.174** | 3.730 | 0.462 | 1.566 | 1.659 |
| `g63_prior` | **3.208** | 3.755 | 0.482 | 1.730 | 2.446 |
| `g63_prior_sham` | **3.180** | 3.722 | 0.452 | 1.737 | 2.815 |

**Arg62's side chain is ~3.2 Å out of position in every arm, and the restraint
does not move it** — `free_s202` 3.201 → `v2` 3.174, a change of **0.027 Å**
against a 3.2 Å error. Glu163 is ~1.6 Å out and moves 0.18 Å. Only Glu63 is
well placed, at 0.42–0.50 Å.

**The error grows outward along the side chain**, which is what makes it a
rotamer error rather than a placement error:

| Arg62 atom subset | error, `g63_free` |
|---|---:|
| all 7 incl. CB (the table above) | 3.22 |
| beyond CB (CG…NH2) | 3.72 |
| tip only (NE CZ NH1 NH2) | 4.75 |
| guanidinium (CZ NH1 NH2) | **5.14** |

So the guanidinium — the only part that can make a salt bridge, and the part
the restraint names — is **~5 Å** out, while the groove backbone it hangs off
is right to 0.17 Å. The 4.2 Å I published originally sits inside this range,
which is consistent with the audit's conclusion that the first table was
assembled from more than one atom set.

Arg62 is the residue Zhao et al. (*iScience* 2022;25(4):104013) identify as
*the* P4 phosphate contact in this structure.

## Why this matters

1. **The 42% improvement is obtained in spite of its own anchors.** The `v2`
   demand is "O3P within 2.2–3.2 Å of Arg62 NH1", and the NH1 it is measured
   against *in the prediction* is ~5 Å from the crystal's. The phosphate
   nevertheless ends 1.22 Å closer to the deposit. So satisfying that demand is
   not the same as reproducing the crystal's geometry, and the mechanism by
   which it helps is not the one the restraint's wording implies. This is the
   most useful thing in this report and it is unaffected by the corrections.

   **Which anchor carries the information is NOT identifiable from these data,
   and my earlier answer was wrong.** All three pairs are restrained together in
   every `v2` sample, so no contrast here can separate them. I had written that
   Glu63 was the carrier because its pair "moves most, 10.208 → 6.714 Å" — but
   **10.208 is the seed-101 free value**, and that distance has a 1.814 Å seed
   effect (p=1.08e-5). Within seed 202 the ordering reverses:

   | pair | `free_s202` | `v2` | moved | crystal | \|`v2`−crystal\| |
   |---|---:|---:|---:|---:|---:|
   | O3P–Arg62 NH1 | 5.893 | 5.077 | −0.816 | 2.698 | 2.379 |
   | O2P–Glu63 OE2 | 8.394 | 6.714 | −1.680 | 4.471 | 2.243 |
   | O1P–Glu163 OE1 | 6.635 | 4.229 | **−2.405** | 4.486 | **0.256** |

   **Glu163 both moves most and is the only pair that ends up right** — and its
   side chain is 1.6 Å out, not 0.5. So anchor accuracy does **not** predict
   which pair complies, which is the opposite of what I argued. I am not
   asserting the Glu163 story either; it merely fits better. Single-pair arms
   are required, and **job 3673665 is running them** (`g63_pair_arg62`,
   `g63_pair_glu63`, `g63_pair_glu163` — each one of `v2`'s three windows alone,
   seed 202, n=10, nothing else changed).

2. **Anchor accuracy bounds the whole approach.** No restraint to Arg62 can
   place the phosphate correctly while Arg62 itself is 4 Å wrong. That is a
   ceiling on side-chain-anchored restraints, and it is a ceiling nothing in
   this project had measured, because **every analysis here has been
   peptide-only.** A peptide Cα RMSD cannot see it; neither can a phosphate
   position error.

   The ceiling is nearer than "3.2 Å" suggests, because the guanidinium
   specifically is ~5 Å out. But note it is a ceiling on *reproducing the
   crystal contact*, not on *improving the phosphate position* — point 1 shows
   those come apart.

3. **It is a better answer to "why does the phosphate land wrong".** Not only
   because the model has no phosphoserine in its vocabulary, but because the
   pocket it has to dock the phosphate into is itself mismodelled at the
   side-chain level, at the one residue that matters most.

## The fix this points at, and it is cheap

**Restrain the phosphate to groove BACKBONE atoms rather than to side-chain
atoms.** The groove backbone is accurate to 0.27 Å; its side chains are not.
A demand anchored on N/CA/C/O near the pocket is anchored on something the
model gets right, so satisfying it should transfer to absolute position instead
of merely to a relative distance.

That is one new arm — same scaffold, same seeds, same n — and it is a
falsifiable prediction: **backbone-anchored restraints should beat
side-chain-anchored ones at matched demand tightness.** Not yet built;
`scripts/build_restraint_input.py` is under audit and must not be edited
mid-pass.

## RETRACTED, same session, before it reached anything

I first found that the unrestrained model picks the **correct partner residue**
— Arg62 — as the nearest basic nitrogen to the predicted P4 phosphorus in
**10/10** samples, at 3.44–3.99 Å against the crystal's 3.334 Å, and concluded
that the error was therefore an *orientation* error around a correctly
identified partner, because the prediction contacted **NH2** where the crystal
uses **NH1**.

**That conclusion is withdrawn.** A guanidinium can be flipped, which would
make the NH1/NH2 distinction a labelling artifact, so I tested it: mean
side-chain error as-labelled **4.227 Å** versus with NH1/NH2 swapped
**4.157 Å**. The two are indistinguishable — the side
chain is not flipped, it is simply **misplaced**, by far more than the
NH1–NH2 separation. At that magnitude "which nitrogen" is not a meaningful
question, and the 10/10 agreement on *residue identity* means much less than it
first appeared: Arg62 is the only basic nitrogen anywhere near the site (the
next, Arg170 NH1, is **12.3 Å** away in the crystal), so picking it is forced
rather than informative.

**That control was weaker than I thought, and the undiluted version passes
more convincingly** (audit, 2026-12-12). Averaging over seven side-chain atoms
when a flip exchanges only two dilutes the test by ~5/7: a real flip could
have moved my statistic by at most a fraction of the NH1–NH2 separation. On
the two exchanged atoms alone:

| arm | NH1/NH2 as-labelled | swapped | recovered |
|---|---:|---:|---:|
| `g63_free` | 5.441 | 5.264 | 0.176 |
| `g63_tri_v2` | 5.385 | 5.239 | 0.145 |

The crystal's own Arg62 NH1–NH2 separation is **2.285 Å**, which is the ceiling
on what a correct unflip could recover. It recovers **0.18 Å** of that. So the
guanidinium is displaced, not mislabelled, and the undiluted test could have
detected a flip had there been one — which the diluted one could not.

What survives: the nearest-partner identity is right, the contact distance is
roughly right, and the absolute position is still 2.7 Å wrong — which is the
observation that motivated looking at the receptor at all.

## Scope

One record (7DYN), one seed (202), n=10 per arm, one checkpoint, Protenix
v0.5.0. The Arg62 error is large and consistent across all five arms and all
50 structures, so it is not a sampling artifact; but it is one deposit, and
whether the model misplaces groove arginines generally is untested and would
need the validation set.
