# PRE-REGISTRATION: does the model represent a two-state equilibrium, and with what probability?

Written **before the job runs**. 2026-12-17, saifsyed08.
Anything not written here is post hoc and will be labelled so.

## The question this isolates

Three failure modes were conflated under "the model collapses onto one state".
They are separable and this experiment separates two of them:

1. **Representation** — can the model produce the alternative conformation at all?
2. **Probability** — does it give it the right mass?
3. **Conditioning** — does the mass depend on the molecular input?

**Conditioning is already answered, on the phospho pair, and the answer is yes.**
Same frame, same seeds, N = 200 per input:

```
  P(state = 7CIR | input 7cir) = 31/200 = 0.155
  P(state = 7CIR | input 7dyn) =  0/200 = 0.000
  Fisher exact p = 2.6e-10
```

The model is **not input-blind**: it shifts its state distribution in the correct
direction, significantly. It assigns far too little mass (0.155 where the crystal
demands ~1). *Caveat recorded now:* the two inputs differ in difficulty, so the
magnitude of conditioning is confounded with that asymmetry. The qualitative
conclusion — conditioning is present — is not.

**pVIPR holds the input FIXED, so it tests representation and probability with
conditioning removed by construction.** That is its whole purpose here.

## What the ground truth actually is

RRKWRRWHL (pVIPR) adopts two backbone conformations differing by a central bulge,
P1-P3 and P7-P9 pinned, P4-P6 swinging ~2-3.7 Å. Established in
`RESULT_identical_inputs_two_conformations_pvipr.md`, **and corrected here**:

**Four deposits model BOTH conformations inside one crystal** at near-equal
occupancy — altloc RMSD and occupancies measured on the deposited files:

| deposit | occ A | occ B | altloc CA RMSD | max dev |
|---|---|---|---|---|
| 1ogt | 0.50 | 0.50 | 2.191 Å | 3.71 Å |
| 5deg | 0.50 | 0.50 | 1.883 Å | 3.33 Å |
| 5ib3 | 0.42 | 0.58 | 2.232 Å | 3.65 Å |
| 5ib4 | 0.63 | 0.37 | 2.396 Å | 3.35 Å |

3dtx, 5ib1 and 5ib2 carry only trivial altlocs (≤ 0.05 Å, 1-3 atoms — side-chain
wobble). Six deposits model a single conformation.

**So this is a documented conformational equilibrium, not a between-deposit
mystery.** The earlier report's framing ("no covariate separates the states") is
superseded: for four deposits there is nothing to separate, because both states
are present at once. The correct target is a **mixture**, not a structure.

## Identical-input assumption: verified at the level the model sees

Boltz's input is (sequence, MSA), so the assumption was checked there, not on the
deposit text. Every chain MSA was resolved by **exact query-sequence match**, which
is itself the test:

- Heavy chain resolves to **4** distinct sequences across the 13: `3bp7_a`
  {1of2, 3b3i, 3hcv, 5ib5}, `4g8g_a` {1ogt, 3b6s, 3dtx, 5ib1-5ib4}, `5def_a`, `5deg_a`.
- β2m resolves to **one** sequence for all 13 (`2bnr_b`).
- Peptide resolves to **three** sequences: unmodified RRKWRRWHL (9 records),
  mono-citrullinated (3b3i, 3b6s), di-citrullinated (3dtx, 3hcv). Citrulline is
  tokenised **UNK** in the MSA.

**The cleanest identical-input set is therefore the 5 records
{1ogt, 5ib1, 5ib2, 5ib3, 5ib4}** — byte-identical heavy chain (`4g8g_a`), β2m and
peptide — whose altloc-A structures span BOTH states. The 9 unmodified records
share an identical peptide but span 4 heavy-chain sequences; they are the
secondary set. Citrullinated records are **not** identical-input comparators and
are analysed separately.

## Training exposure — stated before any claim

**All 13 records are in this project's own `train_ids`, and all are pre-cutoff
(2004-2017) so all were available to Boltz-1 pretraining.** This is therefore a
**maximal-exposure test, not a generalisation test.** No generalisation claim will
be made from it.

What the model was actually shown matters more than that: the processing pipeline
keeps **altloc A only** (`ensemble` has shape (1,) in every processed npz; the
branch test confirms every target is altloc A). So **the training targets are
point structures, never mixtures.** Across the 13 altloc-A targets, 5 encode one
state and 8 the other; across the 9 unmodified ones, 2 and 7.

This gives three distinguishable expectations for P(minority state):

| hypothesis | P(minority state) |
|---|---|
| crystallographic equilibrium (altloc occupancies) | ≈ 0.50 |
| training-target frequency (what the model was shown) | ≈ 0.22 |
| single-answer predictor | ≈ 0.00 |

## Arm and criteria, fixed now

Pretrained `zeroshot_4nny-4nnx_s20261214` (= `boltz1_conf.ckpt`), keyed noise,
50 diffusion samples per record (the proven value; 200 OOMs), 13 records.
Reference states S1 and S2 are the two altloc branches of **1ogt**, which models
both at 0.50/0.50 — chosen because it is the one deposit with equal occupancy and
a full 9-residue second branch. Frame: `score_state_contrast.py`, groove CA only.

- **R1 — representation.** Is each state produced by at least one sample, per
  record? Reported with Jeffreys intervals.
- **R2 — probability.** P(nearer S2) per record and pooled, against the three
  expectations above. **Primary.**
- **R3 — mixture recovery.** Does the ensemble's bimodality match the crystal's?
  Reported as the per-record fraction in each basin, not as a mean structure.
- **R0 — validity.** Every criterion reported raw and gated on BOTH the covalent
  gate and a non-bonded contact gate at 2.2 Å, per correction C2.

**Non-independence is handled explicitly.** 5ib1-5ib5 are one study, one day;
1of2/1ogt are one 2004 study; 3b3i/3b6s one study; 5def/5deg one. Effective n is
**~5 studies, not 13 records.** Per-record results are reported individually and
no pooled interval is quoted without the study count beside it.

## What this experiment cannot license

- **No generalisation claim.** Every record is in train_ids and pre-cutoff.
- **It cannot test conditioning.** The input is fixed by design; the conditioning
  result above comes from the phospho pair and stays there.
- **A failure to produce S2 is not proof that training cannot produce it.** Same
  standing limit as the basin pre-registration.
- **Coverage is not accuracy.** Producing both basins at the right ratio while
  every sample is physically invalid is not success; hence R0.
