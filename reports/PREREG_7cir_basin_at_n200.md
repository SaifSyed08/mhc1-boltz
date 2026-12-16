# PRE-REGISTRATION: is the 7CIR basin reachable at n=200?

Written **before the job runs**. Job submitted the same day; any analysis choice not written
here is post hoc and must be labelled so in the result.

## Why

On the clean 7CIR→7DYN contrast the model collapses: given mono-phosphorylated input it
produces a structure 0.76 Å nearer the di-phosphorylated crystal than its own
(`RESULT_the_predictions_collapse_onto_one_state.md`, commit cd42d8f). Best of 50 existing
draws reaches 1.449 Å against a mean of 2.309 Å. That is an approach, not an arrival, and
every correction design downstream — selection, reweighting, asymmetric objectives — is
ill-posed until we know whether the basin is entered at all at a larger N.

## Arm

Pretrained Boltz-1 (`zeroshot_4nny-4nnx_s20261214`, which is `boltz1_conf.ckpt` weights),
keyed noise, 200 diffusion samples, records 7cir and 7dyn. 7DYN is re-sampled at the same N
so the diversity comparison is matched and the frame is built exactly as every other scorer
builds it.

## The basin criteria, fixed now

All distances are peptide Cα RMSD in the common groove frame of
`score_state_contrast.py` (shared groove CA, `ref` = 7CIR's truth groove).

- **B0 — chemistry.** The sample passes the covalent-bond gate
  (`check_chem_validity.py`). Every criterion below is reported BOTH raw and B0-gated,
  because ~68% of modified-residue samples break geometry and a "success" with a broken
  backbone is not a success.
- **B1 — assignment (PRIMARY).** `rmsd(sample, 7CIR) < rmsd(sample, 7DYN)`.
  No tuned threshold: the sample is simply nearer the crystal its own input encodes.
- **B2 — accuracy.** `rmsd(sample, 7CIR) <= 1.10 Å`. The threshold is set from an
  INDEPENDENT quantity — the model's own demonstrated accuracy on the sibling record
  (7DYN mean 0.982 Å, rounded up) — and not from the 7CIR error distribution, so it is
  not calibrated on the data being tested.
- **B3 — strict.** B1 and B2 together.

## What will be reported

1. **Success probabilities** P(B1), P(B2), P(B3), raw and B0-gated, each with a **Jeffreys
   95% interval** (Beta(k+½, n−k+½)), which is defined at k = 0 — the outcome this
   experiment is most likely to produce.
2. **Best-of-N curves.** E[min rmsd(sample, 7CIR)] for N = 1…200, by resampling N draws
   **without replacement** from the 200, 10,000 resamples, reported with 5th–95th percentile
   bands. Same curve for 7DYN as the positive control.
3. **Conformational diversity before and after fine-tuning.** Mean pairwise peptide Cα RMSD
   within each arm, at matched N, for `zeroshot` / `ft` / `diff` (the existing 50-sample
   dumps) and for `zeroshot` at 200. Paired bootstrap on the arm differences.

## Two inferences this experiment CANNOT license, stated in advance

- **A null does not show that training cannot recover the mode.** If 0 of 200 samples meet
  B1, that bounds the reach of *this* sampler, at *this* N, under *these* weights. It says
  nothing about what a different objective, a longer schedule, guidance, or more data could
  reach. The result will not be written as "the prior lacks the mode."
- **Memorisation is not established by one family.** The pre-/post-cutoff pattern in
  cd42d8f §2 rests on a single informative post-cutoff pair and stays a hypothesis here. It
  is testable only by finding another post-cutoff pair whose crystal separation exceeds the
  error floor — which is what the PTM census is for, not what this job tests.

## Pre-stated failure modes

- If the per-sample groove fit exceeds 1.0 Å on any draw, `score_state_contrast`'s guard
  refuses the pair and no number is reported rather than averaging through a bad frame.
- If the job returns fewer than 200 samples for either record, N is reported as delivered
  and the best-of-N curve is truncated at the delivered N; the curves are not extrapolated.
- 7DYN is the positive control. If its B2-equivalent success rate is not high, the frame or
  the dump is wrong and the 7CIR numbers are not interpretable.

---

# AMENDMENT 1 -- 2026-12-16, written BEFORE any of the 200 samples existed

## What changed

N stays 200. The criteria B1, B2 and B3 are untouched, as are the thresholds,
the chemistry gate, the Jeffreys intervals, the best-of-N resampling and the
7DYN positive control. **Only the batching changes: the 200 samples now come
from four runs of 50 at four distinct seeds instead of one run of 200.**

## Why

Job 3683997 (`diffusion_samples: 200`, one run) completed the full 200-sample
diffusion rollout in ~16 min and then raised CUDA OOM on all three ranks.
Boltz's own `validation_step` OOM handler (`model.py:725`) catches it, prints
`| WARNING: ran out of memory, skipping batch`, and returns -- so the job wrote
zero structures and exited 1.

Job 3684691 tested the hypothesis that the confidence module was the memory
hog, since it is the only stage that batches every sample at once:
`run_confidence_sequentially: true`, everything else identical. **It OOM'd in
the same way at 19:36 against the first run's 19:50. The hypothesis is
falsified; the peak is in the diffusion rollout itself.** 200 samples does not
fit on a 40 GB A100-PCIE for these records, at all, and no cheap config change
makes it fit.

50 samples is not a guess: `runs/eval_val99/capeval_*_4nny-4nnx_s20261214_keyed`
already holds `7cir pred (50,3184,3)` and `7dyn pred (50,3188,3)` for this
checkpoint.

## Why four seeds is sound here, and what it costs

With `BOLTZ_KEYED_NOISE=1` the noise at every atom is a pure function of
`(BOLTZ_SEED, stream, sample index, atom identity, component)`
(`boltz-src/src/boltz/model/modules/diffusion.py:531-578`). Distinct seeds
therefore give disjoint, independent noise fields; four blocks of 50 are 200
distinct draws with no overlap and no reuse. Seeds: 20261216, 20261217,
20261218, 20261219. Config `configs/mhc1_eval_cirdyn_s50.yaml`, which differs
from `mhc1_eval_cirdyn_s200.yaml` only in `diffusion_samples` and in restoring
`run_confidence_sequentially: false` to match the proven 50-sample runs.

**For P(B1), P(B2), P(B3) and the best-of-N curves this is sound**, because all
four of those treat the samples as exchangeable draws from the sampler and
never use the sample index. It is arguably better than one seed, since the
estimate now averages over seed rather than conditioning on one.

**What it costs.** Two things this amendment gives up, stated now rather than
discovered later:

1. **Sample-index pairing across the 200 is gone.** Within a block of 50,
   sample k of 7cir and sample k of 7dyn remain a matched pair. Across blocks
   they are not. So any paired 7cir-vs-7dyn statistic must be computed
   within-block and combined, never across the pooled 200.
2. **Seed is now a nuisance factor.** If the four blocks disagree more than
   binomial sampling allows, that is a finding about seed sensitivity, not
   noise to average away. **I will report the four per-block success counts
   separately alongside the pooled estimate**, so that disagreement is visible
   rather than hidden by pooling.

## Unchanged, and restated because it is the point

Neither of the two inferences this experiment cannot license is relaxed by this
amendment:

- **A null does not show that training cannot recover the mode.** It bounds
  this sampler, at this N, under these weights.
- **Memorisation is not established by one family.**

