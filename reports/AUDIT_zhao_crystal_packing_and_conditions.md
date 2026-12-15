# Crystal packing and growth conditions across the Zhao family

Date: 2026-12-15. Prompted by the question of whether the "true differential" this project
scores models against is phosphorylation-driven at all. Metadata from the RCSB entry API;
lattice contacts computed with gemmi 0.7.5 against symmetry images (`image_idx != 0`),
verified identical with `Ignore.Nothing` and `Ignore.SameChain` so peptide-to-own-symmetry-copy
contacts cannot have been missed.

## The conditions are not matched, and 7CIQ is the odd one out

| PDB | space group | # | T_grow | resol | peptide | precipitant |
|---|---|---|---|---|---|---|
| **7CIQ** | **P 1 21 1** | 4 | **277.15 K** | 1.59 | RRFSRSPIRR | 0.2 M NaCl, Bis-Tris pH 6.5, 25% PEG 3350 |
| 7CIR | P 21 21 21 | 19 | 291.15 K | 1.81 | RRF**(SEP)**RSPIRR | TRIS-HCl pH 7.9, 17.5% PEG 8000 |
| 7CIS | P 21 21 21 | 19 | 291.15 K | 2.10 | RRF(SEP)R(SEP)PIR | TRIS-HCl pH 7.1, 20.5% PEG 8000 |
| 7DYN | P 21 21 21 | 19 | 291.15 K | 2.00 | RRF(SEP)R(SEP)PIRR | ammonium acetate, HEPES pH 7.5, 25% PEG 3350 |

Cells: 7CIQ 43.40 x 52.35 x 93.21, beta = 93.23 deg. The other three 50.7-51.2 x 82.2-82.4 x
108.4-110.0, all angles 90, agreeing within ~1%.

**7CIQ — the unmodified reference, state A in every Zhao contrast this project has run — is in
a different crystal system, grown 14 K colder, at a different pH, from a different buffer.**

## And its peptide is clamped by the lattice, where the others are free

Minimum distance from each peptide residue to any symmetry mate, 4.0 Å cutoff:

```
pos  res      7ciq            7cir     7cis     7dyn
  1  ARG      3.70 A x1       -        -        -
  2  ARG      -               -        -        -
  3  PHE      -               -        -        -
  4  SER      3.59 A x1       -        -        -     <- the phosphosite in the others
  5  ARG      3.07 A x4       -        -        -
  6  SER      -               -        -        -     <- the SECOND phosphosite in 7CIS/7DYN
  7  PRO      -               -        -        -
  8  ILE      3.41 A x1       -        -        -
  9  ARG      1.94 A x28      -        -        -     <- 28 contacts, 1.94 A
 10  ARG      -               -        -        -

7ciq (P 1 21 1):   5 of 10 peptide residues make lattice contacts
7cir (P 21 21 21): 0 of 10
7cis (P 21 21 21): 0 of  9
7dyn (P 21 21 21): 0 of 10
```

So the confound is real and it is one-sided: every 7CIQ-anchored contrast compares a
lattice-clamped peptide against a lattice-free one, and one of the clamps sits on P4, the
phosphosite itself.

## But packing does not generate the measured differential — it suppresses motion

Per-residue CA displacement after superposing on the 180 alpha1/alpha2 CA:

```
                                      rms over peptide   contacting   lattice-free
7CIQ -> 7DYN  (diff. SG, 14 K apart)        2.314 A        1.223 A       3.035 A
7CIQ -> 7CIR  (diff. SG, 14 K apart)        1.843 A        1.352 A       2.229 A
7CIR -> 7DYN  (same SG, same T, both free)  2.534 A          --          2.534 A
```

In both 7CIQ contrasts the displacement is **concentrated at the residues the lattice does
NOT touch** (3.035 Å vs 1.223 Å for 7CIQ→7DYN). Packing restrains the residues it contacts;
it is not manufacturing the signal. The naive worry — that the differential is a packing
artefact — is not what the data show.

## The controlled contrast is the largest and cleanest in the family

**7CIR → 7DYN**: same space group, same growth temperature, cells within 1%, both peptides
entirely lattice-free, and the groove frames superpose at **0.140 Å** (against 0.283 and 0.271
for the 7CIQ contrasts).

```
 pos   disp A
   5    2.235
   6    6.773   <- SER in 7CIR, SEP in 7DYN: the residue that GAINS the phosphate
   7    2.882
   8    2.144
 rms over peptide = 2.534 A
```

Adding one phosphate at Ser6 moves Ser6 by **6.8 Å** — the largest single-residue motion
anywhere in the family — with lattice, temperature and crystal form all controlled. This is
the cleanest phosphorylation-driven conformational change in the dataset, and the project has
not been using it: the Zhao work has run 7CIQ/7CIR and 7CIQ/7DYN, the two contaminated pairs.

## One qualification, from the B-factors

```
         7cir  mainB sideB        7dyn  mainB sideB      (mean CA B: 7cir 21.8, 7dyn 25.4)
  6       SER   27.4  25.0         SEP   45.6  75.7
  7       PRO   31.2  27.6         PRO   45.8  48.0
```

P6 in 7DYN is substantially more mobile than its protein average — main-chain B 45.6 against
a mean of 25.4, side-chain B 75.7. Occupancy is 1.00 in both, so it is fully modelled, but the
position is less precisely determined: B = 45.6 implies an rms positional uncertainty near
0.76 Å, and 75.7 near 0.98 Å. The 6.8 Å displacement is still roughly 9x that uncertainty, so
it is real — but **phosphorylating Ser6 both moves it and disorders it**, and a model scored
only on mean coordinates is being asked to reproduce the mean of a floppier state.

## What this changes

* **The two headline "model underproduces the differential" numbers are on contaminated
  pairs.** `RESULT_the_model_underproduces_the_differential.md` reports 0.13-0.16 for
  7ciq/7dyn and 0.27-0.32 for 7ciq/7cir. Both are 7CIQ-anchored.
* **So is the ANM result.** `anm_linear_response.py` records that for 7CIQ→7DYN the crystal
  displacement direction is nearly absent from Boltz's ensemble (cosine 0.081 against a
  within-state null of 0.352). A model that predicts unconstrained conformations should not
  reproduce a lattice-imposed one, so part of that gap may be the model being right.
* **Both should be recomputed on 7CIR→7DYN**, which needs no new sampling if predictions for
  both records already exist.
* **The conditions are still not identical.** 7CIR and 7DYN differ in buffer (TRIS pH 7.9 /
  PEG 8000 against ammonium acetate-HEPES pH 7.5 / PEG 3350) and resolution (1.81 vs 2.00 Å).
  Same lattice and temperature is a large improvement, not a perfect control, and pH 7.9 vs
  7.5 is not nothing for a phosphate.
* Each entry has a single copy in the asymmetric unit, so there is no NCS-based internal
  error estimate to lean on.
