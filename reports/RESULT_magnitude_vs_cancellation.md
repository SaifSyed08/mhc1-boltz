# Decomposing the differential deficit: magnitude or cancellation?

Date: 2026-12-15. `scripts/analysis/deficit_decomposition.py`, existing keyed arms, 50
samples per record. Run before choosing an intervention, because the two mechanisms call for
opposite fixes.

## The identity

With `D_k = Dbar + e_k` (e_k mean-zero by construction), exactly:

    mean_k |D_k|^2  =  |Dbar|^2  +  mean_k |e_k|^2

    mag  = sqrt(mean|D_k|^2) / |Dt|      does a TYPICAL SAMPLE move far enough?
    coh  = |Dbar| / sqrt(mean|D_k|^2)    how much survives averaging?
    mean/|Dt| = mag * coh

Independent isotropic directions give coh ~ 1/sqrt(n) = **0.141** at n = 50. That null is the
only way to read coh.

## Both mechanisms are real, and magnitude is the larger one

`bp_r0` (w=0, unguided):

| pair | mag | coh | null | mean/\|Dt\| |
|---|---|---|---|---|
| 7cir:7dyn (clean) | 0.410 | 0.625 | 0.141 | 0.256 |
| 7ciq:7cir | 0.462 | 0.586 | 0.141 | 0.271 |
| 7ciq:7dyn | 0.280 | 0.506 | 0.141 | 0.141 |
| 4nny:4nnx (trained) | 0.614 | **0.913** | 0.141 | 0.561 |
| 7s8f:7s8a (control) | **1.104** | 0.723 | 0.141 | 0.798 |
| 7s7e:7s7f (control) | **1.773** | 0.489 | 0.141 | 0.868 |

* **A typical sample moves only 28-46% as far as the crystals do.** That is a genuine
  magnitude deficit, and it is the larger of the two factors: for 7cir:7dyn the mean deficit
  of 0.256 splits as log(0.410) = -0.89 from magnitude against log(0.625) = -0.47 from
  cancellation, so magnitude is about 65% of it.
* **Coherence is far above the independence null** (0.49-0.65 against 0.141). The samples
  are not scattered randomly; they share a large common component. Cancellation is real but
  partial, and "the differential is noise" is refuted.
* **On training data coherence is nearly perfect** (0.913). Fine-tuning fixed coherence on
  the pair it saw and left a pure magnitude deficit (0.614).
* **The controls have mag ABOVE 1**: the model moves further than the (tiny) true
  differential already. There is nothing there to amplify, which is why every gain
  intervention damages them.

## Fixed 3x on the ensemble mean: better on 3 of 18, worse on 13

Paired bootstrap on the difference, 10,000 draws:

| arm | pair | rms a=1 | rms a=3 | diff | 95% CI | |
|---|---|---|---|---|---|---|
| bp_r0 | 7cir:7dyn | 2.000 | 1.297 | **-0.703** | [-0.835, -0.459] | **BETTER** |
| bp_p0pl | 7cir:7dyn | 1.972 | 1.291 | **-0.681** | [-0.840, -0.399] | **BETTER** |
| bp_p0pl | 7ciq:7dyn | 2.118 | 1.883 | **-0.234** | [-0.342, -0.050] | **BETTER** |
| bp_r0 | 7ciq:7dyn | 2.165 | 1.999 | -0.166 | [-0.280, +0.014] | n.r. |
| bp_r0 | 4nny:4nnx | 0.897 | 1.445 | +0.547 | [+0.309, +0.791] | worse |
| bp_r0 | 7s8f:7s8a | 0.389 | 0.780 | +0.391 | [+0.336, +0.456] | worse |
| bp_p2all | 7cir:7dyn | 1.718 | 4.484 | +2.766 | [+2.370, +3.178] | worse |

(13 worse, 2 n.r., full table in the job output.)

**This contradicts the per-sample result, and both are correct.** Applied to individual
samples a 3x gain is worse everywhere; applied to the ENSEMBLE MEAN it is a large win exactly
where `a_mean` is near 3. The two differ because `alpha* = <D,Dt>/|D|^2` has `|D|^2` in the
denominator and does not commute with averaging. Per-sample gains near 1 and a mean gain near
3 are the same fact seen at two levels, not a contradiction.

(By contrast the signed projection used for patching recovery, `<delta,u>/|u|^2`, is LINEAR
in the prediction, so it DOES commute with averaging. The patching recovery numbers need no
analogous correction.)

## Pooled scaling and mean per-pair scaling are different numbers

* **Pooled** optimal gain, one alpha over all 18 arm-pairs, weighted by `|Dbar|^2`: **1.143**
* **Mean of the per-pair optima**, equally weighted: **1.200**, range **-0.226 to 3.766**
* Neither equals the mean of per-SAMPLE gains.

A single global gain fitted to everything is ~1.14, i.e. essentially no amplification. **The
3x is a property of a subset — low-magnitude arms crossed with responsive pairs — not of the
model.** Both of these are oracle quantities (fitted to the crystals) and neither is
deployable.

## The decisive observation: an existing deployable arm already fixes both

`bp_p2all` is contrast guidance at w=2. It is **not** oracle: `src/contrast_guidance.py`
evaluates both denoisers on the SAME noisy coordinates from B's trajectory and uses only the
partner's CONDITIONING, never the partner's crystal.

| | mag | coh | a_mean | E_raw |
|---|---|---|---|---|
| bp_r0, 7cir:7dyn | 0.410 | 0.625 | 3.375 | 0.623 |
| **bp_p2all, 7cir:7dyn** | **0.918** | **0.862** | **0.932** | **0.460** |

Guidance more than doubles per-sample magnitude, lifts coherence from 0.63 to 0.86, and
drives the optimal gain to 0.93 — there is nothing left for a gain control to do. **And
46% of the differential energy is still wrong.**

## So: do not pivot to coherence

Magnitude is the larger single factor, but both levers are already substantially pulled by an
intervention on disk, and after pulling them most of the error remains. With magnitude at
0.92 of truth and coherence at 0.86, the residual is neither amplitude nor variance — it is
**where** the peptide is placed, residue by residue. An intervention aimed at coherence would
be optimising a term worth at most the gap from 0.86 to 1.0.

The next intervention should target directional placement. The queued cross-block z_trunk
patching is the right next measurement, because it asks whether the peptide's relationship
to the GROOVE — as opposed to its internal pair map, which is all that has been patched so
far — is what carries the placement.

## Limits

* Three arms, six pairs, one sample count (50). The four `sweep_s*` seed arms carry only
  7ciq/7cir/7dyn and were not included here; a seed axis would strengthen the coh estimates.
* `coh` is a ratio of norms and is biased upward at small n; at n = 50 against a null of
  0.141 the margin is wide enough that the ranking is safe, but the absolute values are not.
* `bp_p2all` is one guidance setting (w=2, projection "all"); a w-sweep would say whether
  mag 0.918 is near a ceiling or still climbing.
