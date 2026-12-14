# Can guidance be salvaged by rescaling? No -- the error is directional, not overshoot.
Oracle interpolation and the rigid/internal split, on arms already on disk. No tuning.
scripts/analysis/ (displacement_vector_error.py, and the two scripts committed with this report).

**Two measurements, one conclusion. (1) The guidance step is nearly ORTHOGONAL to the correction
7ciq/7cir needs: cosine 0.005 to -0.169 on the ensemble mean, so 0-3% of its error is addressable
by ANY rescaling, and the oracle's optimal coefficient is approximately zero. 7cir's failure is
systematic directional error, not overshoot, and no amount of tuning w can fix it. (2) Guidance
makes 7cir's motion MORE RIGID (29-47% -> 44-63% of the projection) against a crystal change that
is only 24% rigid -- it pushes the wrong KIND of motion. The one surviving positive finding is
real and replicated: the ENSEMBLE-MEAN displacement improves at EVERY seed for 7ciq/7dyn
(0.104/0.184/0.172 A) and 4nny/4nnx (0.084/0.117/0.053 A).**

## 1. Rigid versus internal: is the gain a nudge or a shape change?
Neither the peptide plane nor the residue bands constrain a rigid motion of the peptide within the
groove, and the projection statistic cannot tell the two apart (audit defect 6).

**The crystal change is predominantly INTERNAL:**
| pair | total (A) | rigid | internal | rigid share |
|---|---|---|---|---|
| 7ciq/7cir | 1.843 | 0.896 | 1.613 | **24%** |
| 7ciq/7dyn | 2.314 | 0.968 | 2.103 | **17%** |
| 4nny/4nnx | 1.698 | 0.956 | 1.403 | **32%** |
| 7s8f/7s8a (control) | 0.290 | 0.253 | 0.143 | 76% |
| 7s7e/7s7f (control) | 0.143 | 0.075 | 0.121 | 28% |

**Guidance shifts the predicted motion toward rigid, most where it works least:**
| pair | rigid share of proj at w=0 (s08/s15/s16) | at w=2 | crystal target |
|---|---|---|---|
| 7ciq/7cir | 29 / 31 / 47% | **44 / 52 / 63%** | 24% |
| 7ciq/7dyn | 18 / 16 / 17% | 29 / 26 / 32% | 17% |
| 4nny/4nnx | 24 / 24 / 24% | **23 / 23 / 23%** | 32% |
4nnx -- the pair that works -- is the only one whose rigid/internal mix is stable under guidance and
close to its crystal's. 7cir, the pair that fails, ends with over half its measured gain being rigid
repositioning against a 24% rigid target. **A substantial part of 7cir's published projection is the
peptide sliding in the groove, not changing shape.**

## 2. Oracle interpolation: the ceiling on any rescaling
dp(a) = dp_w0 + a*(dp_w2 - dp_w0), with a* minimising ||dp(a) - d_xtal||^2. This USES the answer, so
it bounds what any scalar schedule could achieve. It is a diagnostic, not a method.

**Per sample:**
| pair | seed | a* (mean +- sd) | RMSE w=0 | RMSE w=2 | RMSE at a* | reduction |
|---|---|---|---|---|---|---|
| 7ciq/7cir | s08/15/16 | 0.14+-0.60 / 0.10+-0.52 / **-0.06**+-0.55 | 1.913/2.051/2.052 | 2.293/2.352/2.626 | 1.813/1.908/1.941 | **5.2/7.0/5.4%** |
| 7ciq/7dyn | s08/15/16 | 0.35 / 0.65 / 0.61 | 2.236/2.156/2.223 | 2.285/2.125/2.306 | 2.047/1.994/2.032 | 8.4/7.5/8.6% |
| 4nny/4nnx | s08/15/16 | 0.62 / 0.65 / 0.52 | 0.993/1.015/0.964 | 0.944/0.946/0.955 | 0.898/0.881/0.877 | 9.6/13.2/9.0% |
| 7s8f/7s8a | s08/15/16 | **-0.67 / -0.72 / -0.76** | 0.448/0.455/0.496 | 0.697/0.711/0.774 | 0.368/0.366/0.382 | 17.8/19.5/22.9% |
| 7s7e/7s7f | s08/15/16 | **-0.54 / -0.53 / -0.61** | 0.298/0.264/0.320 | 0.518/0.537/0.600 | 0.243/0.196/0.242 | 18.5/25.6/24.4% |
The controls' optimal coefficient is strongly NEGATIVE at every seed: the best use of the guidance
step on a control is to apply it BACKWARDS. a* standard deviations of 0.28-0.89 across samples mean
no single coefficient is right even within one arm.

**Ensemble mean (the bias term, which dominates the error):**
| pair | seed | a* | bias w=0 | bias w=2 | bias at a* | reduction | w=2 vs w=0 |
|---|---|---|---|---|---|---|---|
| 7ciq/7cir | s08 | 0.010 | 1.784 | 1.982 | 1.784 | **0.0%** | WORSE by 0.198 |
| 7ciq/7cir | s15 | -0.075 | 1.832 | 2.057 | 1.831 | **0.1%** | WORSE by 0.225 |
| 7ciq/7cir | s16 | -0.355 | 1.887 | 2.224 | 1.860 | **1.4%** | WORSE by 0.337 |
| 7ciq/7dyn | s08 | **1.360** | 2.165 | 2.061 | 2.053 | 5.2% | better by 0.104 |
| 7ciq/7dyn | s15 | **1.423** | 2.100 | 1.916 | 1.897 | 9.7% | better by 0.184 |
| 7ciq/7dyn | s16 | **1.625** | 2.164 | 1.992 | 1.961 | 9.4% | better by 0.172 |
| 4nny/4nnx | s08 | 0.805 | 0.897 | 0.814 | 0.808 | 10.0% | better by 0.084 |
| 4nny/4nnx | s15 | 0.783 | 0.893 | 0.776 | 0.766 | 14.2% | better by 0.117 |
| 4nny/4nnx | s16 | 0.639 | 0.864 | 0.810 | 0.784 | 9.2% | better by 0.053 |
| 7s8f/7s8a | s08/15/16 | -1.01 / -1.10 / -1.14 | 0.389/0.406/0.432 | 0.602/0.608/0.658 | 0.283/0.295/0.299 | 27.2/27.3/30.9% | WORSE by 0.20-0.23 |
| 7s7e/7s7f | s08/15/16 | -0.81 / -0.88 / -0.84 | 0.201/0.213/0.219 | 0.388/0.397/0.410 | 0.113/0.119/0.128 | 43.6/44.0/41.8% | WORSE by 0.18-0.19 |
**On 7dyn the ensemble-mean a* EXCEEDS 1 at all three seeds, i.e. guidance UNDERSHOOTS there** --
the only place in the whole table where more guidance would help. On 7cir a* is at or below zero.

## 3. Overshoot or wrong direction? Cosine between the guidance step and the needed correction
cos(dp_w2 - dp_w0, d_xtal - dp_w0). cos~1 means the direction is right and only the scale is wrong;
cos~0 means rescaling cannot help at all. `cos^2` is the fraction of the squared error that any
rescaling could remove.

| pair | cos per sample (s08/15/16) | cos on ensemble mean | addressable share |
|---|---|---|---|
| 7ciq/7cir | 0.090 / 0.110 / 0.009 | **0.005 / -0.036 / -0.169** | **0.0 / 0.1 / 2.9%** |
| 7ciq/7dyn | 0.150 / 0.270 / 0.254 | 0.317 / 0.429 / 0.423 | 10.0 / 18.4 / 17.9% |
| 4nny/4nnx | 0.354 / 0.429 / 0.359 | 0.435 / 0.514 / 0.419 | 18.9 / 26.4 / 17.6% |
| 7s8f/7s8a | -0.502 / -0.529 / -0.551 | **-0.686 / -0.686 / -0.723** | 47.0 / 47.1 / 52.2% |
| 7s7e/7s7f | -0.609 / -0.601 / -0.646 | **-0.826 / -0.829 / -0.813** | 68.2 / 68.7 / 66.1% |

**This is the cleanest result in the set and it orders every pair.** The guidance step is
anti-aligned with the needed correction on the controls (cos -0.69 to -0.83), orthogonal on 7cir
(0.005 to -0.169), partially aligned on 7dyn (0.32-0.43) and best aligned on 4nnx (0.42-0.51) --
exactly the order of how well guidance performs on them. It is a continuum, not a threshold.

## What follows
* **Do not tune w, and do not run the pre-registered sigma taper.** For 7cir no scalar schedule can
  recover more than 3% of the error, because the step is orthogonal to the target. The taper was
  designed to fix a torsion defect; it cannot touch this one. PLAN_sigma_taper.md is suspended.
* **The defensible claim is now narrow and should be stated this way:** inference-time contrast
  guidance improves the ENSEMBLE-MEAN peptide displacement for 2 of 3 responsive pairs, by 5-14% of
  the displacement error, replicated at 3 independent noise seeds; it degrades the third responsive
  pair and both controls, and it does not improve per-sample structural accuracy except on training
  data. The per-sample full-vector error is worse than predicting no motion for 7ciq/7cir.
* **The controls are now informative, not just reassuring.** cos ~ -0.8 means guidance drives them
  almost exactly backwards. A mechanism that is anti-correlated with the truth on pairs where the
  truth is "do nothing" is producing a systematic artifact, not a weak signal.
* The next question is diagnostic, not developmental: what does the delta actually encode, given it
  is orthogonal to the needed correction on one pair and anti-aligned on the controls?
