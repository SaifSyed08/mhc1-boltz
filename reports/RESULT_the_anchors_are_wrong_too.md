# The phosphate is restrained to anchors the model itself places 4 Å wrong

2026-12-12. Zero GPU — measured from structures already on disk. Qualifies
`RESULT_phosphate_is_controllable.md`, written earlier today, and **retracts an
intermediate claim I formed in the same session** (below).

## The measurement

Side-chain position error of the three groove partners that the `v2` restraint
names, against the 7DYN deposit, **superposed on groove-180 heavy-chain CA —
a frame that fits to 0.27 Å**, so what follows is rotamer error and not fold
error. Mean over each residue's side-chain atoms, n=10 per arm.

| arm | Arg62 | Glu63 | Glu163 | P4 phosphorus |
|---|---:|---:|---:|---:|
| `g63_free` | **4.227** | 0.551 | 2.154 | 2.725 |
| `g63_tri_v2_null` | **4.154** | 0.497 | 1.967 | 2.745 |
| `g63_tri_v2_sham` | **4.169** | 0.527 | 1.954 | 2.437 |
| `g63_tri_v2_wide` | **4.290** | 0.569 | 1.934 | 1.924 |
| `g63_tri_v2` | **4.177** | 0.536 | 1.904 | 1.659 |

**Arg62's side chain is 4.15–4.29 Å out of position in every arm, and the
restraint does not move it** — `free` 4.227 → `v2` 4.177 Å, a change of
0.05 Å. Glu163 is 1.90–2.15 Å out and likewise barely moves. Only Glu63 is
well placed, at 0.50–0.57 Å.

Arg62 is the residue Zhao et al. (*iScience* 2022;25(4):104013) identify as
*the* P4 phosphate contact in this structure. The model misplaces it by more
than 4 Å while getting the groove backbone right to 0.27 Å.

## Why this matters

1. **The 39% improvement is obtained in spite of its own anchors.** The `v2`
   demand is "O3P within 2.2–3.2 Å of Arg62 NH1", and the NH1 it is measured
   against *in the prediction* is 4 Å from the crystal's. The phosphate
   nevertheless ends 1.07 Å closer to the deposit. So satisfying that demand is
   not the same as reproducing the crystal's geometry, and the mechanism by
   which it helps is not the one the restraint's wording implies.
   The likeliest reading is that Glu63 — accurate to 0.5 Å — is the anchor
   carrying the information, which fits the distance table in the earlier
   report: the O2P–Glu63 OE2 pair is the one that moves most, 10.208 → 6.714 Å.

2. **Anchor accuracy bounds the whole approach.** No restraint to Arg62 can
   place the phosphate correctly while Arg62 itself is 4 Å wrong. That is a
   ceiling on side-chain-anchored restraints, and it is a ceiling nothing in
   this project had measured, because **every analysis here has been
   peptide-only.** A peptide Cα RMSD cannot see it; neither can a phosphate
   position error.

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
**4.157 Å**. The two are indistinguishable, and both are ~4.2 Å — the side
chain is not flipped, it is simply **misplaced**, by far more than the
NH1–NH2 separation. At that magnitude "which nitrogen" is not a meaningful
question, and the 10/10 agreement on *residue identity* means much less than it
first appeared: Arg62 is the only basic nitrogen anywhere near the site (the
next, Arg170 NH1, is **12.3 Å** away in the crystal), so picking it is forced
rather than informative.

What survives: the nearest-partner identity is right, the contact distance is
roughly right, and the absolute position is still 2.7 Å wrong — which is the
observation that motivated looking at the receptor at all.

## Scope

One record (7DYN), one seed (202), n=10 per arm, one checkpoint, Protenix
v0.5.0. The Arg62 error is large and consistent across all five arms and all
50 structures, so it is not a sampling artifact; but it is one deposit, and
whether the model misplaces groove arginines generally is untested and would
need the validation set.
