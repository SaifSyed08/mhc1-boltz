> **SUPERSEDED 2026-12-14.** This report tested |dpred|, the UNSIGNED total divergence. The
> amplification hypothesis concerns the SIGNED projection onto the experimental displacement.
> Tested on the right quantity it is SUPPORTED, and the conclusion below that double
> phosphorylation "cannot be the explanation" is WRONG: 7dyn has better directional agreement
> and signal-to-noise than 7cir at every seed. See RESULT_guidance_is_an_amplifier.md. What
> survives here is only that 7cir's UNSIGNED divergence is larger, i.e. off-axis.

# Does the unguided conditioning signal predict guidance success? No.
Re-analysis of existing arms (jobs 3677869, 3678154); no new compute. Configuration frozen.

**7DYN IS DOUBLY PHOSPHORYLATED and 7CIR singly -- that fact is confirmed. But it cannot be the
explanation, because the doubly phosphorylated record has the WEAKER unguided conditioning signal,
not the stronger one. Within responsive pairs the correlation between unguided |dpred| and
guidance gain is +0.19 (n=6), i.e. nothing, and the one comparison that matters runs backwards:
7cir has the LARGEST unguided |dpred| of the post-cutoff records and the SMALLEST, least
reproducible gain. The +0.81 correlation across all pairs is an artifact of pooling controls with
responsive pairs and measures the regime label, not the signal.**

## The phosphorylation sites, read from the cached structures
| record | peptide | phospho sites |
|---|---|---|
| 7cir | ARG ARG PHE **SEP** ARG SER PRO ILE ARG ARG | SEP4 |
| 7dyn | ARG ARG PHE **SEP** ARG **SEP** PRO ILE ARG ARG | **SEP4 + SEP6** |
| 7rzj, 7s8a | GLU PRO ARG **SEP** PRO SER HIS SER MET | SEP4 |
7cir and 7dyn are the same peptide sequence with the same partner (7ciq); 7dyn carries one extra
phosphate. So the comparison is as clean as this benchmark allows.

## The numbers, two seeds, each pair against its own w=0
| pair | sites | regime | seed | \|dpred\| w=0 | \|dpred\| w=2 | proj w=0 | proj w=2 | gain | recovered w=2 |
|---|---|---|---|---|---|---|---|---|---|
| 7ciq/7dyn | 2 | responsive | 15 | 0.551 | 1.273 | 0.232 | 0.560 | +0.328 | 24.2% |
| 7ciq/7dyn | 2 | responsive | 16 | 0.530 | 1.319 | 0.165 | 0.448 | +0.283 | 19.4% |
| 7ciq/7cir | 1 | responsive | 15 | 0.964 | 1.754 | 0.100 | 0.302 | +0.202 | 16.4% |
| 7ciq/7cir | 1 | responsive | 16 | 0.897 | 1.970 | 0.052 | 0.155 | +0.103 | 8.4% |
| 4nny/4nnx | 1 | responsive (TRAIN) | 15 | 1.044 | 1.578 | 0.888 | 1.336 | +0.448 | 78.7% |
| 4nny/4nnx | 1 | responsive (TRAIN) | 16 | 1.078 | 1.587 | 0.929 | 1.334 | +0.405 | 78.5% |
| 7s8f/7s8a | 1 | control | 15 | 0.297 | 0.587 | -0.034 | -0.087 | -0.053 | -30.0% |
| 7s8f/7s8a | 1 | control | 16 | 0.330 | 0.636 | -0.044 | -0.116 | -0.072 | -39.9% |
| 7s7e/7s7f | 1 | control | 15 | 0.181 | 0.453 | -0.026 | -0.115 | -0.089 | -80.3% |
| 7s7e/7s7f | 1 | control | 16 | 0.210 | 0.492 | -0.032 | -0.125 | -0.093 | -93.7% |

## Why the obvious correlation is not evidence
Across all ten rows, r(|dpred| at w=0, gain) = **+0.81**. That number is worthless. Controls have
both a small |dpred| and a negative gain BY DEFINITION of being controls -- their crystals barely
differ, so there is no direction to move along and any movement scores negative. Pooling them with
responsive pairs makes the correlation a restatement of the regime label. This is the same
collinearity trap the project already hit with burial-versus-position-4 (score_phosbench.py
docstring), and it has to be refused the same way.

Restricted to responsive and marginal pairs, where the question is actually asked:
* r(|dpred| at w=0, gain) = **+0.19** (n=6). No relationship.
* r(|dpred| at w=2, gain) = **-0.58** (n=6). If anything the arms that diverge MOST under guidance
  gain LEAST -- consistent with large divergence being damage rather than signal. n=6; not a claim.
* The decisive single comparison: **7cir's unguided |dpred| (0.90-0.96) is nearly twice 7dyn's
  (0.53-0.55), and 7cir is the pair that fails.** The hypothesis predicts the opposite.

## So what does distinguish 7dyn?
Not conditioning-signal strength. Two candidates this data cannot separate:
1. **Crystal displacement size.** 7dyn's crystals differ by 2.314 A against 7cir's 1.843 A. A
   larger, better-defined target direction is easier to project onto and less sensitive to noise in
   the direction estimate.
2. **Direction degeneracy.** With two phosphates the A->B difference may point more consistently;
   with one it may be closer to the sampling noise floor in direction even when large in magnitude.
   7cir's per-sample projections range -0.346 to +0.651 at w=0, i.e. the sign is barely determined.
Distinguishing these needs the per-sample direction distribution, not another arm.

## The confound that outranks all of this
**4nny/4nnx, by far the largest gain (0.405-0.448 A) and recovery (78%), is TRAINING data.** The
two post-cutoff pairs recover 8-24%. Any story about what predicts success is fitted mostly to a
record the model memorised.

## Status of the request
* Absolute recovery percentages: in the table above, per pair per seed.
* Per-state RMSD: unchanged from RESULT_replication_seeds.md -- worst increase +0.182 / +0.194 A.
* Configuration frozen: no parameter was touched; this is re-analysis of arms already on disk.
