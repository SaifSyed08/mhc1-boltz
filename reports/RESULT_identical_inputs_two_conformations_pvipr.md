# RESULT: one sequence, one allele, one study -- two peptide conformations, 3.0 Å apart at P5

Date: 2026-12-16. Author: saifsyed08.
Computed by `scripts/analysis/pvipr_polymorphism.py` over 15 CIF files downloaded
from RCSB (the 15 deposits `scripts/analysis/ptm_pair_census.py` returned as the
only citrulline-bearing MHC-I records in the inventory). gemmi 0.7.5.

## What this was supposed to be

`reports/RESULT_citrulline_pairs_exist_and_are_all_pre_cutoff.md` closed with a
gate: measure the crystal differential *within* each citrulline family before
spending GPU time, because if it sits under the ~0.5-0.8 Å prediction error
floor the falsification test dies before it runs. This is that measurement.

## The citrulline test is dead. Both halves of it.

**VLRDDLLEA (3ft2 CIR vs 3ft4 unmodified, same group, released the same day
2009-04-28) -- the tightest matched PTM pair in the entire inventory, phospho
included -- differ by 0.246 Å peptide Cα RMSD.** Groove fit 0.386 Å, 180 shared
groove Cα, 9 shared peptide Cα. Per-residue deviation never exceeds 0.35 Å.
That is below the error floor. The pair is as uninformative as 7s8f/7s8a.

**RRKWRRWHL (13 deposits, 4 citrullinated) does contain a large differential --
but citrullination does not select it.** The 78 pairwise comparisons split
cleanly into two groups: ~0.12-0.56 Å (same state) and ~1.52-1.79 Å (different
states), with nothing in between -- largest same-state 0.557 Å, smallest different-state
1.523 Å, so the 0.8 Å cluster threshold sits in an empty 1 Å gap and is not
tuned. The split does not track the modification:

| pair | mod A | mod B | peptide Cα RMSD |
|---|---|---|---|
| 3b3i / 3b6s | CIR | CIR | **1.606** |
| 3b3i / 3dtx | CIR | CIR | 0.174 |
| 1ogt / 5ib1 | — | — | **1.654** |
| 5ib3 / 5ib4 | — | — | 0.184 |

Both states occur in citrullinated deposits and both occur in unmodified ones.
**Citrullination is not available as an independent test of generality.** The
single-answer hypothesis gets no new evidence from this route, in either
direction; it stays provisional on the phospho data alone.

## What the census found instead

The two states are a **localised central bulge**, anchored at both termini:

```
3b3i vs 3b6s   (both CIR)         groove fit 0.230   pepRMSD 1.606
  position :    1     2     3     4     5     6     7     8     9
  Cα dev Å :  0.25  0.14  0.48  1.92  3.56  2.42  0.78  0.28  0.12
  residue  :  ARG   ARG   LYS   TRP   CIR   ARG   TRP   HIS   LEU

1ogt vs 5ib1   (both unmodified)  groove fit 0.217   pepRMSD 1.654
  position :    1     2     3     4     5     6     7     8     9
  Cα dev Å :  0.19  0.17  0.57  2.01  3.53  2.64  0.78  0.28  0.19
```

Same signature in both. P1-P3 and P7-P9 are pinned; P4-P6 swing, with P5 Cα
moving ~3.0-3.6 Å. This is a backbone rearrangement of exactly the kind the
phospho project is chasing, at 4-7x the magnitude of the phospho differentials.

### Nothing I measured separates the two states

| ruled out | how |
|---|---|
| peptide modification | both states contain CIR and unmodified deposits |
| MHC sequence | **0 of 275 heavy-chain positions separates the clusters.** Only 5 positions vary at all across the 13 deposits (77, 114, 116, 152, 211) and none splits them |
| residue 116 (the B27-subtype position) | HIS in 3b3i and 3hcv (state 2) *and* in 1of2 and 5ib5 (state 1); ASP in 3dtx/5ib1/5ib2 (state 2) *and* in 1ogt/3b6s/5def/5ib3/5ib4 (state 1) |
| crystal form | both states appear in P 1 21 1 and in P 21 21 21 |
| lattice contacts | 12 of 13 deposits have 0-1 peptide residues within 4.0 Å of any symmetry image (5ib5 has 2); the family is lattice-clean, unlike 7CIQ (5 of 10, P4 included) |
| multiple ASU copies | only 5ib5 has two peptide copies; they agree to 0.094 Å |

The sharpest case: **5ib1, 5ib2, 5ib3 and 5ib4 are identical at every one of the
275 resolved heavy-chain positions, carry the identical unmodified RRKWRRWHL,
and were released the same day (2017-02-01) by the same group -- and 5ib1/5ib2
sit in one state while 5ib3/5ib4 sit in the other, P5 Cα 3.0 Å apart.**

### What this does NOT establish

- Not that *nothing* determines the state. I measured the heavy chain, the
  peptide, the space group, lattice contacts and ASU copies. I did **not** read
  β2m sequence, bound ions or ligands, cryoprotectant, pH, soak or temperature.
  The honest claim is **no covariate I measured separates them**, not that the
  structures are unexplained.
- Not that both states are equally populated in solution. Deposit counts (8 vs
  5) are a record of what crystallised, not a Boltzmann weight.
- Not that the 2004 deposits (1of2, 1ogt, 2.20/1.47 Å) are directly comparable
  in quality to the 2017 series.

## Why this matters more than the citrulline test would have

It is a test of the memorisation hypothesis that the phospho data cannot run,
and it has 13 deposits instead of 1 informative pair.

`reports/RESULT_the_predictions_collapse_onto_one_state.md` recorded that the
post-cutoff pairs collapse onto one state while the one pre-cutoff pair with a
resolvable separation (4nny/4nnx) is diagonal, and recorded the memorisation
reading of that as a *hypothesis on n=1*. RRKWRRWHL is pre-cutoff: **both
conformations were in the literature, and in Boltz-1's training window, before
the 2021-09-30 cutoff.**

That makes the prediction sharp and the inference symmetric:

- If Boltz-1 collapses onto one state here, **memorisation cannot be the
  explanation for the post-cutoff collapse** -- the model has seen both answers
  for literally identical input and still returns one. The defect would be in
  the objective or the architecture, not in the training inventory.
- If Boltz-1 produces both states here, memorisation survives as the
  explanation, and the post-cutoff collapse is a coverage problem that more
  data could fix.

Either outcome is informative, which is what the 7CIR basin experiment alone is
not. And because the peptide sequence is **identical** across the contrast,
there is no sequence confound at all -- the cleanest contrast available
anywhere in this project.

### The caveat that applies to any model run on this family

A single-answer predictor is *correct* to return one structure per input only if
one structure is right. Here two are. Any metric that scores a prediction
against one deposit will penalise a model that produced the other, correctly.
Scoring on this family must use the cross-error matrix
(`scripts/analysis/cross_error_matrix.py`), not RMSD to a chosen deposit.

## Reproduce

```
python -I scripts/analysis/pvipr_polymorphism.py <dir-of-cifs>/*.cif
```
