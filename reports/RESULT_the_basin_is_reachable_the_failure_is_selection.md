# RESULT: the 7CIR basin IS reachable. The failure is selection, not generation.

Date: 2026-12-16. Author: saifsyed08.
Executes `reports/PREREG_7cir_basin_at_n200.md` + amendment 1, both written and
committed before any of the 200 samples existed (`3c3f84c`, `835f509`).
Analysis: `scripts/analysis/basin_at_n200.py`. Jobs 3684866-3684869, pretrained
`zeroshot_4nny-4nnx_s20261214`, keyed noise, 4 x 50 samples at
BOLTZ_SEED 20261216/17/18/19. N = 200 delivered, as pre-registered.

## The answer

**AMENDED 2026-12-17 — read this first.** The 0.824 Å figure below is **backbone
recovery**, and that sample carries a 1.29 Å non-bonded clash. Separating the two
claims: the 7CIR **backbone** is reachable at 0.824 Å; the best **fully valid**
sample (covalent gate AND no contact under 2.2 Å — only 2 of 200 qualify) reaches
only **2.492 Å**, and is nearer 7DYN than 7CIR. "Chemically intact" below means
the covalent-bond gate only, which does not test non-bonded contacts. See
`RESULT_the_selector_fails_and_why.md` §C2.

**The model does generate the 7CIR conformation.** Best of 200 against 7CIR's own
crystal is **0.824 Å**, and that sample passes the covalent gate. The second best,
**0.947 Å**, is also chemically intact and comes from a **different seed block**.
At best-of-50 the figure was 1.449 Å, which looked like an approach; it was not
an approach, it was an undersampled arrival.

`RESULT_the_predictions_collapse_onto_one_state.md` showed the model places the
mono-phosphorylated input 0.76 Å nearer the di-phosphorylated crystal than its
own, in all three arms. That is still true of the *mean*. What this experiment
adds is that it is not true of the *support*: the right basin is entered,
rarely, and the model cannot tell when it has entered it.

**This moves the defect from generation to selection, and that is the whole
difference between a hopeless problem and a tractable one.** A rescorer cannot
reach a mode the sampler never visits. It can reach one visited 1-15% of the
time.

## Pre-registered criteria, as delivered

Crystal separation |D| = 2.534 Å over 10 peptide Cα. N = 200.

| criterion | raw | Jeffreys 95% | B0-gated | Jeffreys 95% |
|---|---|---|---|---|
| **B1 assignment (PRIMARY)** `rmsd(A) < rmsd(B)` | **31/200 = 0.155** | [0.110, 0.210] | **8/51 = 0.157** | [0.077, 0.274] |
| **B2 accuracy** `rmsd(A) ≤ 1.10 Å` | 2/200 = 0.010 | [0.002, 0.032] | 2/51 = 0.039 | [0.008, 0.120] |
| **B3 strict** | 2/200 = 0.010 | [0.002, 0.032] | 2/51 = 0.039 | [0.008, 0.120] |

Chemically intact: 51/200 = 25.5% for 7cir.

### Per-block, as amendment 1 required

| seed block | n | B1 | B2 | B3 | intact |
|---|---|---|---|---|---|
| 20261216 | 50 | 6 | 0 | 0 | 14 |
| 20261217 | 50 | 13 | 0 | 0 | 17 |
| 20261218 | 50 | 6 | 1 | 1 | 9 |
| 20261219 | 50 | 6 | 1 | 1 | 11 |

POST HOC homogeneity test (not pre-registered): χ² = 5.612 on 3 df, **p = 0.132**.
The blocks agree within binomial sampling, so **seed is not a real factor** and
pooling the four blocks is sound. The 13 in block 20261217 is +2.0 sd, not a
regime change.

## Positive control: the frame and the dump are sound

7DYN against its own crystal, same frame, same N: **123/200 = 0.615**
[0.546, 0.680] at the B2-equivalent threshold. The pre-registration required
this to be high or the 7CIR numbers would not be interpretable. It is.

```
mean B->B 0.992   mean B->A 2.552   mean A->A 2.232   mean A->B 1.697
```

The collapse signature is intact and unchanged at N = 200: A→B (1.697) still
beats A→A (2.232) on the mean by 0.54 Å.

## Best-of-N

```
   N   E[min->A]     [p5    p95]   E[min->B] control
   1      2.228    1.531   2.762        0.993
   5      1.784    0.947   2.217        0.574
  10      1.588    0.824   2.069        0.492
  50      1.136    0.824   1.533        0.393
 100      0.965    0.824   1.275        0.367
 200      0.824    0.824   0.824        0.351
```

Ten smallest rmsd to 7CIR: 0.824, 0.947, 1.245, 1.275, 1.275, 1.317, 1.415,
1.427, 1.485, 1.531. Counts below threshold: 1 under 0.90 Å, 2 under 1.00,
3 under 1.25, 9 under 1.50, 38 under 2.00.

The curve does not flatten by N = 200, so **200 is not the ceiling**.

## What this does NOT show

- **It does not show that training can recover the mode**, and it does not show
  that it cannot. The pre-registration forbade reading a null that way; a
  positive result does not license the converse either. This bounds *this*
  sampler at *this* N under *these* weights, nothing more.
- **It does not establish memorisation**, which still rests on one informative
  post-cutoff pair. See `RESULT_identical_inputs_two_conformations_pvipr.md`
  for the test that could settle it.
- **"Reachable" is not "routinely reached."** 2 of 200 draws clear the
  pre-registered accuracy bar. A production pipeline drawing 10 samples has a
  ~10% chance of a single B1 success and essentially no chance of a B2 one.
- **The asymmetry is undiminished.** Best of 200 against 7DYN is 0.351 Å against
  0.824 Å for 7CIR. The model remains far better at the state it collapses onto.
- The gated positive control is 3/11 = 0.273, which looks poor but rests on
  n = 11: only **11/200 = 5.5%** of 7DYN samples are chemically intact, against
  25.5% for 7CIR. 7DYN carries two phosphosites (SEP4 and SEP6) and so has twice
  the opportunity to break. The RAW control at 0.615 is what validates the frame.

## The chemistry gate is orthogonal to the conformational error

POST HOC, and it matters for how the two defects are attacked:

```
             mean rmsd(A)   B1 rate
  intact  51      2.222      0.157
  broken 149      2.236      0.154
```

**Breaking covalent geometry neither causes nor accompanies the collapse.**
These are two independent defects, and fixing the bond geometry will not move
the state assignment. Any design that treats them as one problem is mis-specified.

## What this licenses next

The earlier differential-rescoring probe
(`RESULT_the_predictions_collapse_onto_one_state.md`) found that the distance of
the sequence-implied SEP4-Arg5 salt bridge correlates with error at ρ = +0.30 to
+0.34, against Boltz's own confidence at ρ = −0.08 — roughly 4x the information,
but applied to 9 of 50 samples it moved only ~0.1 Å and was dismissed as "signal,
not a rescorer."

That dismissal was correct about the effect size and wrong about the value,
because it was measured when the target looked unreachable. With the basin
confirmed at 1-15% occupancy, a selector does not need to improve the mean — it
needs to find the 2 samples in 200 that are already right. That is a different
and much easier problem, and ρ = +0.3 against ρ = −0.08 is a real starting edge.

**Reproduce:**
```
python scripts/analysis/basin_at_n200.py --a 7cir --b 7dyn \
  --arms capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261217,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261218,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261219
```
