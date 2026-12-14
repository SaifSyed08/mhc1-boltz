# Contrast pilot (w=0, job 3676127): GO under the pre-registered rule, but provisional

Per-step D_B - D_A at the SAME noisy coordinates, scored through `score_pair`.
8 guided records, 10 samples, keyed noise.

| pair | regime | seen | late proj | frac>0 | late abs(dpred) |
|---|---|---|---|---|---|
| 7ciq/7cir | responsive | post | 0.049 | 0.64 | 0.234 |
| 7ciq/7dyn | responsive | post | 0.013 | 0.43 | 0.188 |
| 4nny/4nnx | responsive | **train** | 0.310 | 0.72 | 0.360 |
| 3fqt/3fqu | marginal | train | 0.008 | 0.43 | 0.112 |
| controls (4) | control | 3 post, 1 train | -0.008 to 0.019 | | 0.082-0.127 |

Rule: (1) post-cutoff 2/2 and responsive 3/3 positive -> PASS; (2) responsive/control
abs(dpred) = 2.26x (need 1.5x) -> PASS. **Verdict GO.**

## Why this GO is provisional
* **Inertness check failed: 0/8 identical to typing_off, max 75.7 A.** The pilot drew 10
  samples and the baseline 50, so either guidance at w=0 is not inert or sample k's noise
  depends on the sample count. Not distinguishable from this run. The per-step scoring is
  unaffected (A is evaluated on B's own x_t), but the final-sample comparisons are. The
  amplification job's w0 arm uses 50 samples to separate the two.
* **Margins are small and the biggest effect is the training pair.** Post-cutoff late
  projections are 0.049 and 0.013 A against crystal displacements of 1.8 and 2.3 A;
  7ciq/7dyn has frac>0 = 0.43, i.e. below chance. 4nny/4nnx, a training pair, is 6x larger.
  Excluding it, responsive/control abs(dpred) is still ~1.9x, so criterion 2 survives.
* **The signal lives at high sigma and is gone by sigma<1.** Projection is 0.2-0.3 at
  sigma>500 for 7ciq/7cir and ~0 by step 180. The "last third" window is mostly steps where
  everything is ~0 anyway; this dilutes the late number. The rule was not edited after
  seeing it. A sigma-window arm is a reasonable follow-up, labelled exploratory.
* Rule amended before any score existed (4 -> 3 responsive pairs) after the guard refused
  4no2<-4no0 (16 atoms) and 5ieh<-5iek (6): the unmodified partner resolves atoms the
  phospho record lacks.

Next: `scripts/ls6_contrast_amp.slurm` (w = 0, 2, 1, 4 at 50 samples).

## Update: inertness resolved (job 3676167, arm w0 at 50 samples)
* **w=0 guidance is inert to numerical tolerance.** Against the unguided 50-sample baseline,
  sample k matches sample k (nearest-neighbour index = k for every record checked); mean
  |d| 0.004-0.16 A, typical max < 0.5 A, worst single sample 2.8 A (7dyn). That is GPU float
  noise, not different noise. My bit-identity check was the wrong test and reported failure.
* **The pilot's mismatch was the sample count**: 10-sample pilot vs 50-sample runs differ by
  0.2-35 A per sample, and the pilot differs from the w0 arm exactly as it does from typing_off.
  So keyed noise is matched across arms only at EQUAL sample count. Per-step (same-x_t) scoring
  was never affected; any pilot final-sample comparison against the 50-sample baseline was.
* The provisional flags on margins and the train pair still stand.
