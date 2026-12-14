# Was the unmodified prediction ever the right origin? For two pairs, no -- and that is most of the error.
Analysis of arms already on disk; no tuning; scripts/analysis/reference_origin.py.

**Yes, the project assumed it implicitly and never tested it. The identity
delta = d_xtal + (e_B - e_A) means the reference's own error enters the guidance direction with a
minus sign, and the matched-noise design bets those errors cancel. Measured, the bet pays ONLY on
the controls, where cos(e_A, e_B) = +0.80 to +0.89 -- i.e. precisely where there is nothing to find.
On the responsive pairs the two errors are ANTI-correlated (-0.30 to -0.48), so they ADD. Replacing
the reference with crystal A lifts 7ciq/7dyn's per-sample direction from cos 0.22-0.36 to
0.875-0.888 and 4nny/4nnx's from 0.86 to 0.91 -- but does NOT help 7ciq/7cir (0.17 -> 0.10). So
there are two different failures: 7dyn and the controls are REFERENCE-limited, and 7cir is
TARGET-limited -- its own phospho-state prediction is wrong (e_B = 2.07-2.12 A, the worst in the
set) and no origin can rescue it.**

## The identity, and whether the errors cancel
With e_A = D_A - xa and e_B = D_B - xb, exactly: `delta = D_B - D_A = d_xtal + (e_B - e_A)`.
Values on the ensemble mean, where the error is bias-dominated:

| pair | rms e_A | rms e_B | cos(e_A, e_B) | \|e_B - e_A\| | \|d_xtal\| | noise/signal |
|---|---|---|---|---|---|---|
| 7ciq/7cir | 1.62-1.74 | **2.07-2.12** | +0.52 to +0.58 | 1.78-1.89 | 1.843 | **0.97-1.02** |
| 7ciq/7dyn | 1.62-1.74 | 0.70-0.87 | **-0.37 to -0.48** | 2.10-2.17 | 2.314 | **0.91-0.94** |
| 4nny/4nnx | 0.46-0.52 | 0.57-0.64 | **-0.30 to -0.35** | 0.86-0.90 | 1.698 | **0.51-0.53** |
| 7s8f/7s8a | 0.48-0.53 | 0.70-0.74 | **+0.80 to +0.85** | 0.39-0.43 | 0.290 | 1.34-1.49 |
| 7s7e/7s7f | 0.43-0.46 | 0.37-0.38 | **+0.88** | 0.20-0.22 | 0.143 | 1.41-1.53 |

**The noise/signal ratio orders every pair monotonically against how well guidance works**, across
all 15 rows:

| pair | \|e_B - e_A\| / \|d_xtal\| | cos(delta, d_xtal) |
|---|---|---|
| 4nny/4nnx | 0.51-0.53 | **+0.92** |
| 7ciq/7dyn | 0.91-0.94 | +0.51 to +0.64 |
| 7ciq/7cir | 0.97-1.02 | +0.09 to +0.25 |
| controls | 1.34-1.53 | **-0.10 to -0.23** |
This is the single cleanest regularity found in the project. The guidance direction is as good as
the differential prediction error is small relative to the real displacement -- nothing more.
It also explains the controls' anti-alignment without any appeal to a special mechanism: their
differential error is 1.3-1.5x their true displacement, so delta is mostly error, and the sign of
that error happens to oppose the small true change.

## Translation versus changing the reference itself
These are different operations and only one of them is still available:
| pair | \|e_A\| | translation part | shape part |
|---|---|---|---|
| 7ciq (partner of 7cir and 7dyn) | 1.62-1.74 | 0.56-0.62 | **1.52-1.63** |
| 4nny | 0.46-0.52 | 0.25-0.31 | 0.38-0.42 |
| 7s7e | 0.43-0.46 | 0.33-0.35 | 0.27-0.30 |
`contrast_delta` already subtracts the mean over all shared atoms (`remove_mean=1` in every arm), so
**the translation column is already neutralised and no re-centring of the reference can buy
anything.** The contamination is conformational: for 7ciq the shape part is 2.6x the translation
part in RMS, about 87% of the squared error. Changing the reference means changing WHICH STRUCTURE
is the origin, not where it sits.

## Alternative origins: what is identifiable without target information
Per-sample cosine between the implied direction and the true d_xtal:

| pair | D_B - D_A (current) | D_B - mean(D_A) | D_B - crystal A |
|---|---|---|---|
| 7ciq/7cir | 0.172 / 0.137 / 0.095 | **0.070 / 0.035 / 0.026 (worse)** | 0.099 / 0.091 / 0.121 |
| 7ciq/7dyn | 0.311 / 0.363 / 0.219 | 0.198 / 0.271 / 0.200 (worse) | **0.887 / 0.875 / 0.888** |
| 4nny/4nnx | 0.866 / 0.857 / 0.866 | 0.843 / 0.807 / 0.839 (worse) | **0.911 / 0.888 / 0.912** |
| 7s8f/7s8a | -0.062 / -0.108 / -0.105 | -0.046 / -0.070 / -0.094 | +0.059 / +0.043 / +0.077 |
| 7s7e/7s7f | -0.114 / -0.139 / -0.151 | -0.054 / -0.071 / -0.082 | +0.111 / +0.108 / +0.179 |

* **The ensemble-mean reference, the one substitute needing no target information, is WORSE at every
  seed for every pair.** That is informative in its own right: averaging the reference destroys the
  per-sample noise matching, so the matched keyed noise IS doing real work -- the first direct
  evidence of that, since every earlier test only showed the noise matched, not that matching helped.
* **Crystal A as reference transforms 7dyn (0.22-0.36 -> 0.875-0.888) and improves 4nnx and both
  controls, but does not help 7cir.** 7cir's failure is in D_B, not in the origin.

## This is not purely an oracle: it is a different problem setting
Crystal A is experimental information about the UNMODIFIED member, not about the phosphorylated
target. In many real phosphopeptide studies the unmodified structure is already solved and the
question is what the phosphate does to it -- exactly the setting `D_B - crystal A` describes. So
this is a legitimate, more constrained problem than de novo prediction of both states, and in that
setting the guidance direction is nearly correct for the one post-cutoff record that is not training
data (cos 0.89) and for the training record (0.91). **That is the most promising remaining direction
in the project and it was invisible while the reference went unexamined.**
It is NOT inference-time-applicable in the original sense, and any report using it must say so.

## What this changes
1. **Stop treating "guidance fails on 7cir" and "guidance fails on controls" as one phenomenon.**
   They have different causes: 7cir's phospho-state prediction is itself wrong; the controls' and
   7dyn's reference is wrong.
2. **7cir should be dropped from any claim about the mechanism and reported as a prediction failure**
   -- its e_B of 2.07-2.12 A against a 1.843 A displacement means the model does not place that
   peptide at all, so it cannot test a method for moving it.
3. The seed-to-seed fragility of 7cir now has an explanation consistent with everything else: with
   noise/signal at 0.97-1.02, the direction is a coin flip, and seeds differ in which way it lands.

## Limits
Three seeds, five pairs, and e_A is shared between 7cir and 7dyn because they share partner 7ciq, so
those two rows are not independent in the reference column. The crystal-A substitution is computed
post hoc on existing samples, NOT by re-running guidance with that reference -- it bounds the
direction available, and does not show what a trajectory guided that way would produce.
