# Boltz collapses onto one conformer per peptide family, independent of chemical state

Saif refuted the previous framing with a counterexample from my own table: **7CIR
is the phosphorylated member of its pair and 8 of its 10 samples sit closer to the
unmodified 7CIQ crystal.** "Phospho-like irrespective of input" is withdrawn. The
hypothesis he proposed instead — that within a peptide family both inputs favour
the *same* conformer regardless of which state that conformer came from — is what
the data support.

Job 3674992, 21 records, 10 samples each, 180 shared groove Cα per family.
Families are **derived**, not assumed: records join when peptide sequences match
after erasing phosphorylation (SEP→S, TPO→T, PTR→Y) and heavy chains match.
21 records → 10 families, 8 with more than one member.

## Pose frequency and best RMSD, within family

Cells are `samples-nearest/total` and `best RMSD`; `*` marks the record's own crystal.

**EPRSPSHSM — 4 members.** Crystals form two groups 0.74–0.87 Å apart
(7rzd≈7rzj, 7s8a≈7s8f).

| record | → 7rzd | → 7rzj | → 7s8a | → 7s8f |
|---|---|---|---|---|
| 7rzd (unmod) | 4/10 0.358* | 2/10 0.354 | 0/10 0.508 | 4/10 0.492 |
| 7rzj (phos) | **8/10** 0.375 | 1/10 0.388* | 0/10 0.604 | 1/10 0.546 |
| 7s8a (phos) | **5/10** 0.301 | 4/10 0.311 | 1/10 0.506* | 0/10 0.524 |
| 7s8f (unmod) | **6/10** 0.295 | 2/10 0.318 | 1/10 0.405 | 1/10 0.385* |

**All four members' modal pose is 7rzd. Only 1 of 4 recovers its own crystal
modally** — and the two phosphorylated members both collapse onto the *unmodified*
conformer. This is the clearest refutation of a phospho bias.

**RQASIELPSMAV — separation 2.540 Å.**

| record | → 4no0 | → 4no2 |
|---|---|---|
| 4no0 (unmod) | **0/10** 1.708* | **10/10** 0.650 |
| 4no2 (phos) | 0/10 1.807 | 10/10 0.565* |

Total collapse onto 4no2. The unmodified record **never once** samples nearest its
own crystal, and its best reach is 1.708 Å against 0.650 Å to the wrong state.

**GLLGSPVRA — separation 0.755 Å.** Both members 10/10 onto 3fqu; 3fqt reaches
0.664 Å to its own versus 0.325 Å to 3fqu.

**RRFSRSPIRR — 3 members, separations 1.84 / 2.31 / 2.53 Å.**

| record | → 7ciq | → 7cir | → 7dyn |
|---|---|---|---|
| 7ciq (unmod) | 2/10 1.235* | 0/10 2.267 | **8/10** 0.557 |
| 7cir (1×phos) | **7/10** 1.073 | 2/10 1.401* | 1/10 1.378 |
| 7dyn (2×phos) | 1/10 1.044 | 0/10 2.295 | **9/10** 0.517* |

Two of three collapse onto 7DYN. **7CIR, the phosphorylated member, collapses onto
the unmodified 7CIQ pose.** Our target 7DYN is the family's dominant conformer and
is sampled well (0.517 Å, 9/10) — the failure is that 7CIQ borrows it.

**RQASLSISV — separation 1.698 Å. The exception.**

| record | → 4nnx | → 4nny |
|---|---|---|
| 4nnx (phos) | **8/10** 0.557* | 2/10 0.864 |
| 4nny (unmod) | 1/10 0.930 | **9/10** 0.398* |

**Both members resolve their own state.** 4NNX/4NNY is now the sole success across
every metric applied — direction cosine, oracle margin, displacement error against
control, and modal pose.

Below the crystal-form floor (3fqw/3fqx 0.145 Å, 7s7e/7s7f 0.143 Å, and
7rzd/7rzj 0.084 Å within the big family) nearest-pose assignment is noise and is
reported only for completeness. 4no3/4no5 at 0.504 Å is borderline; both members
favour their own.

## The principle

> **Within a peptide–MHC family, Boltz converges on a single dominant conformer
> and applies it to every chemical state of that peptide. The identity of that
> conformer is not predictable from phosphorylation state — it is the unmodified
> pose in one family (7rzd), singly phosphorylated in two (3fqu, 4no2) and doubly
> phosphorylated in another (7dyn).**

**4 of 5 families with real crystal separation show this collapse.** It is not a
phosphorylation bias, and it is not an inability to sample the phospho pose — it
is sequence-level mode collapse that overrides chemical state.

## What this says about selection, which was Saif's question

Separating the usual pose from what a selector could recover:

| family | collapsed-away record | modal freq to own | **best RMSD to own** | usable? |
|---|---|---:|---:|---|
| EPRSPSHSM | 7s8f | 1/10 | **0.385** | yes |
| EPRSPSHSM | 7s8a | 1/10 | **0.506** | yes |
| GLLGSPVRA | 3fqt | 0/10 | 0.664 | marginal |
| RRFSRSPIRR | 7ciq | 2/10 | 1.235 | marginal |
| RQASIELPSMAV | 4no0 | 0/10 | 1.708 | **no** |

**Selection has real room in the small-separation families and little in the large
ones.** The correct pose is rare but reachable at 0.39–0.51 Å for the 7s8a/7s8f
pair; for 4no0 it is not in the ensemble at any usable accuracy. So selection is a
partial fix whose value shrinks exactly where the conformational change is largest
— which is the regime that matters.

## Limits
* 8 scorable families, 5 above the crystal-form floor, 10 samples each.
* Oracle minima are optimistic by construction.
* All records are train-or-validation era; no absolute accuracy claim.
* 4NNX/4NNY is still **not replicated at a second seed**, and it now carries the
  entire weight of being the one case that works.

## What this predicts, and how to break it
If the collapse is sequence-level, then **increasing sample count should not fix
4no0** — the mode is wrong, not merely rare. And a family's dominant conformer
should be predictable from training-set composition rather than from chemistry.
Both are cheap to test, and the second would turn this from an observation into
the predictive principle the project is after.
