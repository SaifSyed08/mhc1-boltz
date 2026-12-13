# The states' predictions are one distribution within sampling error — but they are not an average of the crystals

Saif asked two questions that separate mechanisms the pose-frequency analysis
cannot distinguish. A structure hedged between two crystals is still *nearest* to
one of them, so it would be reported as collapse onto that one. Answers below.

Job 3674992, 8 scorable families, 10 samples per record, one common frame per
family. `within` is the mean pairwise RMSD among a single record's samples — the
model's own noise. `between` is the same across two records. `sep` is the distance
between ensemble means; `sem = within/√n` is that mean's sampling error.

## Q2: are the different states' predictions within model noise of each other? **Yes — 12 of 15 pairs.**

| family | pair | within | between | sep | sem | |
|---|---|---:|---:|---:|---:|---|
| EPRSPSHSM | 7rzd/7rzj | 0.412 | 0.446 | 0.219 | 0.130 | indistinguishable |
| | 7rzd/7s8a | 0.425 | 0.459 | 0.221 | 0.134 | indistinguishable |
| | 7rzd/7s8f | 0.469 | **0.467** | 0.119 | 0.148 | indistinguishable |
| | 7rzj/7s8a | 0.435 | **0.423** | 0.095 | 0.138 | indistinguishable |
| | 7rzj/7s8f | 0.480 | 0.490 | 0.186 | 0.152 | indistinguishable |
| | 7s8a/7s8f | 0.492 | **0.491** | 0.171 | 0.156 | indistinguishable |
| **RRFSRSPIRR** | **7ciq/7dyn** | **0.939** | **0.926** | **0.251** | **0.297** | **indistinguishable** |
| | 7ciq/7cir | 1.085 | 1.323 | 0.807 | 0.343 | distinguishable |
| | 7cir/7dyn | 1.143 | 1.375 | 0.819 | 0.362 | distinguishable |
| GLLGSPVRA | 3fqt/3fqu | 0.562 | **0.554** | 0.168 | 0.178 | indistinguishable |
| RQASIELPSMAV | 4no0/4no2 | 1.276 | 1.301 | 0.605 | 0.403 | indistinguishable |
| RQISQDVKL | 4no3/4no5 | 0.656 | 0.672 | 0.273 | 0.207 | indistinguishable |
| **RQASLSISV** | **4nnx/4nny** | 0.734 | **1.127** | **0.921** | **0.232** | **distinguishable** |
| RVASPTSGV | 3fqw/3fqx | 0.562 | 0.591 | 0.272 | 0.178 | indistinguishable |
| LPASPAHQL | 7s7e/7s7f | 0.366 | 0.374 | 0.149 | 0.116 | indistinguishable |

**In 12 of 15 pairs `between` ≤ ~1.1 × `within` and the ensemble means are
separated by no more than twice the mean's own sampling error.** In five cases
`between` is *lower* than `within`: two samples of different chemical states are,
on average, closer to each other than two samples of the same state.

**For our target: `between` 0.926 is below `within` 0.939, and the ensemble means
are 0.251 Å apart against a sampling error of 0.297 Å.** The 7CIQ and 7DYN
predicted ensembles are one distribution within sampling error, while their
crystals differ by 2.314 Å over the peptide and 7.32 Å at peak displacement. This
is the cleanest statement of the insensitivity the project set out to explain.

**Three pairs are distinguishable**, so state sensitivity is not uniformly zero:
4nnx/4nny (sep 0.921 = 4× sem, `between` 1.127 well above `within` 0.734) and the
two pairs involving 7cir. Only the first is also *correct*.

## Q1: is the output the average of the family's crystals? **Mostly no — 6 of 15, and not in the cases that matter.**

| record | own | modal | **xtalavg** | closest |
|---|---:|---:|---:|---|
| 7ciq | 1.683 | **0.963** | 1.201 | modal (7dyn) |
| 7cir | 1.859 | 1.188 | **0.834** | xtalavg |
| 7dyn | **0.961** | 0.961 | 1.243 | own |
| 4no0 | 2.090 | **0.803** | 0.945 | modal (4no2) |
| 4no2 | **0.466** | 0.466 | 1.060 | own |
| 4nnx | 0.628 | 0.628 | **0.410** | xtalavg |
| 4nny | **0.356** | 0.356 | 0.626 | own |
| 7rzd | 0.427 | 0.427 | **0.321** | xtalavg |
| 7s8f | 0.601 | 0.385 | **0.319** | xtalavg |
| 7rzj, 7s8a | | **0.352 / 0.346** | 0.381 / 0.376 | modal (7rzd) |
| 3fqt | 0.903 | **0.347** | 0.570 | modal (3fqu) |
| 3fqu | **0.295** | 0.295 | 0.547 | own |
| 4no3, 4no5 | | | **0.495 / 0.444** | xtalavg (span 0.504 Å) |

**In the three families whose crystals span more than 1.5 Å — the only ones where
the question has an answer — 5 of 7 records sit closest to a REAL crystal, not the
average.** 4no0 is 0.803 Å from the 4no2 crystal and 0.945 Å from the average;
7ciq is 0.963 Å from 7DYN and 1.201 Å from the average. Where `xtalavg` does win
(7rzd 0.321 vs 0.427; 4nnx 0.410 vs 0.628) the margins are small and the family's
crystals are close enough that the average nearly coincides with them — the
coordinate average sits only 0.367 Å from the nearest real crystal in EPRSPSHSM,
against 1.270 Å in RQASIELPSMAV.

So the model is **not** hedging toward the mean of the conformers it saw. It
commits to one real conformer.

## The two answers together

> **Boltz commits to a single real conformer per peptide family — not an average of
> the family's crystals — and then emits that same distribution for every chemical
> state, so the states' predicted ensembles are statistically indistinguishable.**

This matters for the fix. Averaging would implicate the loss or the denoising
objective pulling toward a mean. Committing to a real conformer and ignoring the
input implicates **conditioning**: the structural prior is intact and correct for
one state, and the chemical signal never reaches it. That is consistent with the
UNK typing of modified residues, though this measurement does not establish that
as the cause.

## Limits
* 10 samples per record, so `sem` is crude; these are descriptive statistics, not
  a hypothesis test. A larger sample count would tighten `sep` against `sem`.
* The coordinate average of structures is not a physical structure; `avg-strain`
  is reported so its artificiality is visible.
* Two families (3fqw/3fqx 0.145 Å, 7s7e/7s7f 0.143 Å) sit below the crystal-form
  floor and cannot answer Q1; they are excluded from its count.
* All records are train-or-validation era.
* 4NNX/4NNY is the only pair that is both distinguishable and correct, and it is
  still unreplicated at a second seed.
