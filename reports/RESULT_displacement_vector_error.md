# The full displacement vector: guidance is worse than predicting no motion on 7ciq/7cir
Exact computation, not a bound, on arms already on disk. Decomposition identity verified to 1e-16
(RMSE - sqrt(bias^2 + variance) = 0.0000 in all 45 rows). scripts/analysis/displacement_vector_error.py.

**Saif derived a Jensen lower bound of 2.315 and 2.590 A on the guided full-vector displacement
error for 7ciq/7cir at seeds 15 and 16, against 1.843 A for predicting NO MOTION AT ALL. Verified
exactly: 2.352 and 2.626 A. Both exceed the bound, as they must, and both are worse than the
zero-motion baseline. 7ciq/7cir is worse than zero-motion at EVERY seed, guided and unguided. The
controls are worse too, and guidance roughly doubles their error. Only 4nny/4nnx (training) is
clearly better than zero-motion; 7ciq/7dyn is better but marginally, and at two of three seeds
guidance makes it WORSE than w=0.**

## Root-mean-square error of the predicted displacement, against the crystal displacement
All in A, /sqrt(n_pos) convention, directly comparable to `rms_xtal` and `proj`.
`zero` = predict dp = 0, i.e. claim phosphorylation moves nothing.

| pair | seed | zero | w=0 | w=2 | verdict |
|---|---|---|---|---|---|
| 7ciq/7cir | s08 | 1.843 | 1.913 | **2.293** | worse than zero at both |
| 7ciq/7cir | s15 | 1.843 | 2.051 | **2.352** | worse than zero at both |
| 7ciq/7cir | s16 | 1.843 | 2.052 | **2.626** | worse than zero at both |
| 7ciq/7dyn | s08 | 2.314 | 2.236 | 2.285 | better than zero; **guidance worse than w=0** |
| 7ciq/7dyn | s15 | 2.314 | 2.156 | 2.125 | better; guidance helps slightly |
| 7ciq/7dyn | s16 | 2.314 | 2.223 | 2.306 | better than zero; **guidance worse than w=0** |
| 4nny/4nnx (TRAIN) | s08 | 1.698 | 0.993 | 0.944 | clearly better; guidance helps |
| 4nny/4nnx (TRAIN) | s15 | 1.698 | 1.015 | 0.946 | clearly better; guidance helps |
| 4nny/4nnx (TRAIN) | s16 | 1.698 | 0.964 | 0.955 | clearly better; guidance helps |
| 7s8f/7s8a (control) | s08-16 | 0.290 | 0.448-0.496 | **0.697-0.774** | worse than zero; guidance ~doubles it |
| 7s7e/7s7f (control) | s08-16 | 0.143 | 0.264-0.320 | **0.518-0.600** | worse than zero; guidance ~doubles it |

## Why the projection statistic concealed this: parallel versus orthogonal error
| pair | seed | arm | parallel error | orthogonal error |
|---|---|---|---|---|
| 7ciq/7cir | s15 | zero | 1.843 | 0.000 |
| 7ciq/7cir | s15 | w=0 | 1.778 | 1.021 |
| 7ciq/7cir | s15 | w=2 | **1.654** | **1.672** |
| 7ciq/7cir | s16 | w=2 | 1.826 | 1.888 |
| 7ciq/7dyn | s15 | w=2 | 1.808 | 1.117 |
| 4nny/4nnx | s15 | w=2 | 0.435 | 0.840 |
| 7s8f/7s8a | s15 | w=2 | 0.392 | 0.593 |
**Guidance buys about 0.19 A along the crystal direction and pays about 1.67 A off it.** The
published statistic measures only the parallel component, so it recorded the 0.19 A and was blind
to the 1.67 A. This is the mechanism of the whole discrepancy, and it is not subtle: for 7cir at
w=2 the orthogonal error EXCEEDS the parallel error.

## Bias versus variance
| pair | seed | arm | bias (ensemble mean) | sd (sampling) |
|---|---|---|---|---|
| 7ciq/7cir | s15 | w=0 / w=2 | 1.832 / 2.057 | 0.922 / 1.141 |
| 7ciq/7dyn | s15 | w=0 / w=2 | 2.100 / **1.916** | 0.489 / 0.920 |
| 4nny/4nnx | s15 | w=0 / w=2 | 0.893 / **0.776** | 0.484 / 0.541 |
| 7s7e/7s7f | s15 | w=0 / w=2 | 0.213 / 0.397 | 0.155 / 0.362 |
Error is bias-dominated everywhere: the ensemble MEAN displacement is wrong, not merely noisy. So
drawing more samples cannot fix it. Guidance raises the sampling spread in every arm (e.g. 7dyn
0.489 -> 0.920), which is the ensemble-diversity increase reported earlier, seen here as a cost.
Ensemble-mean accuracy is better than per-sample accuracy throughout, as expected, and for 7dyn and
4nnx guidance improves the ensemble mean (2.100 -> 1.916; 0.893 -> 0.776) even where per-sample
accuracy does not improve. That is the strongest surviving statement in guidance's favour.

## Correction to the scorer
`recovered` is a regression coefficient <dp, d_xtal>/||d_xtal||^2, not a distance. The scorer's
docstring and printed legend said "1.0 = the crystal displacement exactly". The forward direction is
true (dp == d_xtal gives 1.000) but the CONVERSE IS FALSE and that is how the legend was being read:
recovered == 1.0 constrains only dp's component along d_xtal and leaves the orthogonal component
unbounded. Both the docstring and the printed legend are corrected to say so and to point here.

## What this does to the project's claims
* **"Guidance moves the peptide toward its own crystal state" is not supported for 7ciq/7cir** -- on
  the full vector it moves further away than standing still, at all three seeds.
* **It is supported, weakly, for 7ciq/7dyn** (better than zero-motion at all three seeds; ensemble
  mean improves) **and clearly for 4nny/4nnx, which is training data.**
* **It is refuted for both controls**, where guidance roughly doubles an error that was already
  above zero-motion.
* Combined with the replication result, the defensible claim shrinks to: on one post-cutoff record
  (7dyn) and one training record (4nnx), guidance improves the ENSEMBLE-MEAN displacement; it does
  not improve per-sample structural accuracy anywhere except 4nnx.

## Caveat on the amplification framing
At w=2 the update is D_B + 2(D_B - D_A) = 3 D_B - 2 D_A, so the implied difference from A is
3(D_B - D_A): **a factor of 3 is the ALGEBRAIC expectation of the formula, not an emergent property
of the trajectory.** Measured factors on the published statistic are 2.26-3.02x for the post-cutoff
pairs with bootstrap 95% CIs of [1.60, 3.78], [1.98, 3.00], [1.83, 4.26] (7dyn) and [1.29, 6.36],
[0.87, 16.06], [-21.96, 26.75] (7cir) -- all consistent with 3, and 7cir's are too wide to say
anything. Only 4nny/4nnx differs significantly from 3 (1.39-1.50x, CIs [1.32,1.47] / [1.42,1.61] /
[1.38,1.50]), i.e. attenuated. **There is therefore NO evidence of emergent amplification; the data
are consistent with the update doing exactly what its algebra says, slightly attenuated.** The
earlier report framing this as a mechanistic discovery overstated it and is corrected.
