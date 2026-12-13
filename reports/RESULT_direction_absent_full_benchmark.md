# The displacement direction is absent from Boltz's ensemble for 10 of 11 paired complexes

Complete benchmark, single verified configuration, job 3674992, all 21 records
dumped, 10 diffusion samples each, pretrained `boltz1_conf.ckpt`, confidence off.

## Method
For each pair, both members' samples are superposed into **one common frame** (the
phospho record's truth groove, at heavy-chain positions resolved in both, ≥120 Cα).
The crystal displacement field over peptide Cα is `d_xtal = phospho truth −
unphospho truth`; the predicted field is `d_pred = phospho sample − unphospho
sample`.

* `cos` — mean cosine of `d_pred` with `d_xtal`
* `best` — the most aligned single sample pair: is the direction present *at all*
* `null` — mean |cosine| of **within-state** differences, which carry no state information
* `bestnull` — the **matched** control for `best`: the maximum over within-state pairs.
  Both are maxima, so comparing `best` to a mean would be inflated by construction.
* `proj` — mean projection onto the unit crystal direction, in Å

## Results

| pair | cos | best | null | bestnull | proj | \|dxtal\| | reading |
|---|---:|---:|---:|---:|---:|---:|---|
| 3fqt/3fqu | 0.014 | 0.840 | 0.369 | 0.935 | 0.03 | 2.26 | absent |
| 3fqw/3fqx | 0.073 | 0.673 | 0.394 | 0.770 | 0.21 | 0.44 | absent |
| **4nny/4nnx** | **0.743** | 0.958 | 0.380 | 0.857 | **2.61** | 5.09 | **represented** |
| 4no0/4no2 | 0.162 | 0.743 | 0.323 | 0.722 | 0.90 | 8.80 | marginal |
| 4no5/4no3 | 0.176 | 0.700 | 0.309 | 0.743 | 0.41 | 1.51 | absent |
| 5iek/5ieh | 0.031 | 0.446 | 0.236 | 0.579 | 0.07 | 0.34 | absent |
| 7s7e/7s7f | −0.035 | 0.547 | 0.266 | 0.671 | −0.06 | 0.43 | absent |
| 7ciq/7cir | 0.114 | 0.799 | 0.405 | 0.836 | 0.64 | 5.83 | absent |
| **7ciq/7dyn** | **−0.004** | 0.868 | 0.502 | 0.918 | **0.03** | **7.32** | **absent** |
| 7rzd/7rzj | 0.011 | 0.418 | 0.201 | 0.509 | 0.02 | 0.25 | absent |
| 7s8f/7s8a | −0.009 | 0.698 | 0.312 | 0.749 | −0.04 | 0.87 | absent |

**Direction absent in 10 of 11. Represented in 1. For our own target the crystal
peptide moves 7.32 Å and the mean predicted motion along that direction is 0.03 Å
— 0.4% of it — with the best of 100 sample pairs (0.868) *less* aligned than the
best pair of same-state samples (0.918).**

Restricting to the five pairs with a crystal change above the 0.287–0.870 Å
crystal-form floor (3fqt/3fqu, 4nny/4nnx, 4no0/4no2, 7ciq/7cir, 7ciq/7dyn):
**one represented, one marginal, three absent.**

## The well-defined problem

> Boltz does not represent the conformational consequence of phosphorylation.
> The correct displacement direction is not merely unselected — it is not present
> in the sampled ensemble at all, measured against a matched within-state control
> on 11 paired crystal structures.

**This rules out conformer selection as a fix**, on direct measurement rather than
argument: for 10 of 11 pairs a perfect selector over these samples has nothing
better than chance to select. It also rules out the cheapest physics prior —
elastic-network linear response does not predict the direction either (four force
models, two nulls, nine pairs, one hit in 36 tests).

What remains is **conditioning**, **generation**, or **training**.

## What must not be over-read

* **4NNY/4NNX is not replicated.** This arm and the earlier partial dump are the
  same deterministic configuration — 0.743, 0.014 and 0.073 reproduce to three
  decimals, which shows determinism, not independence. A second *seed* is required
  before this pair means anything, and every measurable explanation for why it
  works has already come back null (burial, sterics, H-bonds, electrostatics all
  identical to the clearest failure; displacement concentration and coherence
  refuted across nine pairs).
* **Four of eleven pairs have `|dxtal|` below 1 Å**, at or under the crystal-form
  floor. "Absent" is close to meaningless for those; they are listed for
  completeness, not evidence.
* **Contamination is not excluded.** Every record is train-or-validation era.
  Removing the crystal from the metric does not remove memorisation from the
  behaviour.
* **A field-level cosine can be carried by one position.** Per-residue cosine is
  the next free analysis and would say whether 4NNX is right everywhere or once.
* This measures *direction*, not conformer *frequency*. Two ensembles can share a
  direction profile and differ in how often each mode appears.

## The decisive next experiment
Predict both members of each pair with an **identical fixed noise seed**, so the
only difference between the two runs is the input features and any output
difference is *caused* by the phosphate. Our averaging over independent samples
mixes the seed difference with the state difference, and existing runs are not
seed-aligned by index (same-index over cross-index distance ratios 0.55, 0.86,
0.97, 0.98, 1.06). This one run decides whether chemical-state amplification has
any signal to amplify, or whether only training can create one. It must be run with
`BOLTZ_DROP_LEAVING_ATOMS=1` so state sensitivity is not measured through broken
chemistry.
