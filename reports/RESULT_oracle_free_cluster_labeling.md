# Oracle-free cluster labeling: majority vote within each conditioning arm, gated by seed-stability

2026-12-21. Closes the gap flagged in `RESULT_burial_shape_fingerprint.md`: unsupervised
P4-P7 burial clustering splits samples into two real shape-groups with no crystal reference,
but *labeling* which cluster is correct for a given target had no oracle-free answer yet.

## The method

1. Pool samples from both conditioning arms of a pair, compute the window burial profile
   (same convention as the rest of tonight's work).
2. K-means, k=2, z-scored, many random seeds (50 here).
3. **Stability check (fully oracle-free, uses only which batch each sample came from, which
   is always known)**: across the 50 seeds, how often does conditioning-arm-A's own majority
   land in a different cluster than conditioning-arm-B's own majority? This needs no crystal
   truth — it only checks whether the two arms' own sample pools disagree about which cluster
   they belong to, which is observable from the samples alone.
4. If stable (high agreement across seeds): **label each arm's majority cluster as that
   arm's own state.** No reference profile, no crystal, nothing beyond arm bookkeeping.

## Validation (here, oracle information is used only to CONFIRM the method -- not inside it)

| family | majority-vote label agrees with crystal-truth label | seed-stability (50 runs) |
|---|---|---:|
| 7CIR-conditioned | yes | 100% |
| 7DYN-conditioned | yes | (same run) |
| 4NNX-conditioned | yes | 88% |
| 4NNY-conditioned | yes | (same run) |
| 3FQT/3FQU | n/a -- clustering itself doesn't separate here | 4% |

**4/4 agreement** across every tested arm in the two families where clustering carries a
real signal. Critically, **the stability check itself predicts this without any crystal
check**: 100% and 88% (the two working families) vs. 4% (the family that doesn't work,
already known from `RESULT_burial_shape_fingerprint.md`'s truth-divergence gate). The
stability number and the truth-divergence number were computed independently and agree —
two different oracle-involving and oracle-free routes to the same conclusion about which
families this is usable on.

## What this does and does not solve

**Does**: gives a complete, internally self-checking, fully oracle-free procedure --
generate both arms, cluster, check seed-stability (oracle-free gate), label by within-arm
majority (oracle-free label), retrieve from the matched cluster. Every step after sample
generation needs zero reference structure.

**Does not**: this was validated only on families where a crystal reference existed for
*both* states, used solely to confirm the method -- never inside it. It has not been tried
on a genuinely novel target where neither state is solved. The stability-check gate is the
honest substitute for that confirmation at deployment time, but it is one more inference
step removed from ground truth than the families tested here, and should be treated with
appropriate caution the first time it's used on something truly unknown.

**Also unresolved**: *why* majority-vote tracks truth at all -- i.e. why the model's own
majority output, at least in burial-shape space, leans toward the conditioned state rather
than collapsing onto a shared wrong mode. `basin_selector.py`'s own atypicality hypothesis
predicted the opposite (majority = wrong) and was refuted (rho +0.046, not negative) --
consistent with what's found here, but not yet explained mechanistically.

## Retrieval check: does the matched cluster actually buy anything?

Restricting to the oracle-free matched cluster and taking its best sample, vs random
baselines, vs the full-ensemble oracle ceiling:

| arm | matched cluster size | best in matched cluster | random top-1 | full-ensemble oracle |
|---|---:|---:|---:|---:|
| 7CIR-conditioned | 141/200 | **0.824** | 2.232 | 0.824 |
| 4NNX-conditioned | 40/50 | **0.459** | 0.710 | 0.459 |

In both cases the matched cluster **contains the actual full-ensemble best sample** --
filtering to it loses nothing against the oracle ceiling while discarding the worse 59/200
(7CIR) or 10/50 (4NNX) of the ensemble, using only the fully oracle-free labeling rule above.
This is a genuine, practical pre-filter: it doesn't by itself pick the single best sample
(that still needs a within-cluster score, e.g. raw P6 burial, which does work within the
matched cluster), but it safely shrinks the search space with no reference structure at any
point in the process.

## Addendum, 2026-12-21: noise_scale=1.5 diversity probe -- clean negative

Tested whether raising the diffusion sampler's `noise_scale` (every config in this
project uses 1.0, never varied) surfaces the alternate phospho-state more often, on the
theory that more sampling diversity could lower the achievable oracle-best RMSD.

**Result: decisive failure, not a maybe.** At `noise_scale=1.5` (7cir/7dyn, n=50, seed
30261221, job 3700715), chemical validity collapsed from ~13-15/100 (the established
noise_scale=1.0 baseline) to **0/100** -- every sample broke, with peptide-bond
violations up to 3.757 A (a real bond is ~1.33 A). Mean RMSD also got WORSE, not better
(2.534 -> 3.080 A, flagged explicitly by the scoring script's own comparison). More
stochasticity did not trade chemistry for coverage; it destroyed geometry outright with
no compensating benefit. Not pursuing further tuning of this knob -- 1.5x is already
past the point of being useful, and the direction (more noise helps) is the wrong one to
chase here.

Separately: the first confidence-head pilot (job 3700605) ran through
`ls6_captest_eval.slurm`'s capacity-test checkpoint path
(`runs/captest/zeroshot_4nny-4nnx_s20261214/final.ckpt`), which was directly confirmed
to hold **zero** `confidence_module` keys -- the exact landmine `ls6_eval_val99.slurm`'s
own comments warn about (`train.py` loads with `strict=False`, silently gives a
randomly-initialised confidence head, no warning). The resulting pLDDT values were
identical across all 50 samples per record and clustered near 0.49 -- noise from an
untrained head, not real confidence. Resubmitted (job 3701045) calling
`ls6_eval_val99.slurm` directly against `data/assets/boltz1_conf.ckpt` (documented
elsewhere as holding 6162 real confidence_module keys), the only checkpoint path this
project has verified actually carries trained confidence weights.
