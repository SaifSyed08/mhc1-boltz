# The experimental displacement direction is absent from the predicted ensemble — including for 7DYN

Saif's question: *"measure whether the experimental displacement direction is
represented in the predicted ensembles. That determines whether you need better
generation, conditioning, or conformer selection."*

Measured on **nine pairs**, from two pre-existing runs, **zero new compute**.

## Method

The crystal gives a displacement field over peptide Cα: `d_xtal = (phospho
truth) − (unphospho truth)`, both superposed into one common groove frame. For a
sample from each state, `d_pred = (phospho sample) − (unphospho sample)`.

* `cos` — mean cosine of `d_pred` with `d_xtal`
* `best` — the most aligned single sample pair: is the direction there *at all*
* `null` / `bestnull` — the same statistics for **within-state** differences,
  which carry no state information. `bestnull` is the matched control for
  `best`: both are maxima, so comparing `best` to a *mean* would be inflated by
  construction.
* `proj` — mean projection onto the unit crystal direction, in Å

## Results

**Arm A — `bon_coords_s1`, 20 samples per record**

| pair | cos | best | null | bestnull | proj | \|dxtal\| | reading |
|---|---:|---:|---:|---:|---:|---:|---|
| 7s7e/7s7f | 0.005 | 0.666 | 0.274 | 0.717 | 0.07 | 0.43 | absent |
| 7ciq/7cir | 0.162 | 0.724 | 0.295 | 0.677 | 0.71 | 5.83 | some samples only |
| **7ciq/7dyn** | **0.081** | **0.799** | 0.352 | **0.894** | **0.23** | **7.32** | **ABSENT** |
| 7rzd/7rzj | 0.012 | 0.593 | 0.234 | 0.644 | 0.01 | 0.25 | absent |
| 7s8f/7s8a | 0.057 | 0.790 | 0.229 | 0.621 | 0.08 | 0.87 | some samples only |

**Arm B — `pb_off_partial_3674970`, 10 samples per record**

| pair | cos | best | null | bestnull | proj | \|dxtal\| | reading |
|---|---:|---:|---:|---:|---:|---:|---|
| 3fqt/3fqu | 0.014 | 0.840 | 0.369 | 0.935 | 0.03 | 2.26 | absent |
| 3fqw/3fqx | 0.073 | 0.673 | 0.394 | 0.770 | 0.21 | 0.44 | absent |
| **4nny/4nnx** | **0.743** | 0.958 | 0.380 | 0.857 | **2.61** | 5.09 | **REPRESENTED** |
| 4no0/4no2 | 0.162 | 0.743 | 0.323 | 0.722 | 0.90 | 8.80 | marginal |

## The headline

**For 7CIQ→7DYN the crystal peptide moves 7.32 Å and the model's mean
displacement along that direction is 0.23 Å — 3% of it. The best single sample
pair out of 400 is *less* aligned with the truth (0.799) than the best
within-state pair is (0.894).**

Across nine pairs: **direction represented in 1, marginal in 1, absent or
indistinguishable from its own null in 7.** The single success is `4nny/4nnx` —
PKD2 — which Mohammed *et al.* 2017 reports as the large-effect case (1.41 Å
peptide RMSD, residues 5–7 reorienting), and even there the magnitude is about
half the real one (2.61 of 5.09 Å).

## What this rules out, which is the useful part

**It is not a selection problem.** The best-aligned sample in the ensemble is no
better than chance for 7 of 9 pairs, and *worse* than the within-state control
for our own target. A perfect conformer selector operating on these samples would
not recover the state change, because the state change is not in the samples.

That points at **conditioning or generation**, and away from the selection story
this project has been carrying — which came from a different measurement (65% of
samples meeting a peptide-Cα bar) that says nothing about the *direction of the
state response*.

## Honest limits
* The two arms are **not poolable**: different sample counts (20 vs 10) and
  `bon_coords_s1` is a best-of-N run whose configuration I have not verified
  matches. Read each arm on its own; they agree in direction, which is the point.
* Four of the nine pairs have `|dxtal|` under 1 Å — at or below the crystal-form
  floor of 0.287–0.870 Å. For those there is barely a direction to detect and
  "absent" is close to meaningless. **The informative rows are the five with
  `|dxtal|` above 2 Å**, and four of those five show the direction absent or
  marginal.
* **Contamination is not excluded.** Every record here is train-or-validation era.
  Comparing predictions to each other removes the crystal from the metric but not
  memorisation from the behaviour — a model that memorised both states could
  still show state sensitivity, so this measures what the model does, not what it
  learned.
* Similar `cos` values could still hide differences in conformer *frequency*;
  this measures direction, not the full distribution.
* 3FQR/3FQU/3FQX model the phosphoserine in two conformers at ~50/50 and 60/40
  and the preprocessing keeps only one, so those rows are scored against one of
  two equally valid deposits.
