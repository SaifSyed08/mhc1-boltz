# Boltz's confidence head, run against the real checkpoint: results and a reproducibility gap

2026-12-21. Answers Saif's standing request: confidence + RMSD of Boltz's top-ranked
prediction, our pick, and the oracle-best pick, Spearman(confidence, RMSD), peptide vs
overall pLDDT, and chemical validity, for 7CIR/7DYN seed 20261216 (one of the four
50-sample seed blocks making up the 200-sample ensemble).

## A bug caught before it became data

The first attempt (job 3700605) ran through `ls6_captest_eval.slurm`'s capacity-test
checkpoint path (`runs/captest/zeroshot_4nny-4nnx_s20261214/final.ckpt`), which has
**zero** `confidence_module` keys (checked directly by loading the state dict) -- the
exact landmine `ls6_eval_val99.slurm`'s own comments warn about: `train.py` loads with
`strict=False`, silently initializes a random confidence head, and emits numbers that
look like data. All 50 samples per record got the identical ~0.49 pLDDT -- the tell.
Resubmitted (job 3701045) calling `ls6_eval_val99.slurm` directly against
`data/assets/boltz1_conf.ckpt`, the checkpoint confirmed to hold 6162 real
confidence_module keys. Confidence now genuinely varies per sample (pep_plddt
0.71-0.84 across the pool, not a flat 0.49) -- the fix worked.

## Boltz's own ranking formula (read directly from `boltz-src/src/boltz/model/model.py:1292`)

`confidence_score = (4*complex_plddt + iptm) / 5`, falling back to `ptm` if `iptm` is
all-zero (single-chain). Used below as "Boltz's top-ranked prediction."

## A reproducibility gap, found and diagnosed before trusting anything downstream

Coordinate check against the original (non-confidence) basin block for the same stated
seed (`capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216`): **7DYN reproduces
exactly (0.0 Å max deviation across all 50 samples). 7CIR does not** -- every sample
shows a real deviation (0.04-2.6 Å), confirmed not a sample-reordering artifact (checked
every pa[i] against every pb[j]; index-aligned was already the best match). Also
confirmed not a same-run DDP-rank inconsistency: 7CIR was processed redundantly on 2 of
this job's 3 ranks (world_size=3 does not divide evenly into 2 records), but those two
copies agree with each other to within 0.04 Å. The divergence is specifically between
this run and the *original* basin block, for 7CIR only. Root cause not fully pinned;
most likely candidate is an interaction between the keyed-noise seeding scheme and
record processing order/position, which differs between a 3-way-DDP confidence run and
whatever produced the original block. **Consequence: the specific samples behind the
already-published 0.947/0.824 Å numbers (computed on the original full 200-sample pool)
cannot be assumed to exist at the same index in this run's pool.** Everything below uses
this run's own samples, self-consistently (confidence and RMSD from the same forward
pass) -- not stitched to the old basin-block numbers.

## 7CIR (this run's own 50-sample pool, not the full 200)

- Boltz top-1 (sample #34): confidence_score=0.9747, pep_rmsd=2.530 Å (rank 32/50 by
  RMSD -- a mediocre pick). Chemically intact.
- Oracle-best in this pool (sample #36): pep_rmsd=1.487 Å, confidence_score=0.9744
  (rank 3/50 by confidence -- close, but not Boltz's actual top pick). Chemically intact.
- Spearman(confidence_score, pep_rmsd): rho=-0.262, p=0.066 -- **not significant**.
  Spearman(pep_plddt, pep_rmsd): rho=-0.247, p=0.084. Spearman(complex_plddt, pep_rmsd):
  rho=-0.246, p=0.086. Confidence is essentially uninformative about RMSD here, matching
  the project's established finding that confidence does not track conformational state
  quality for 7CIR's phospho-switch.
- Applying the established P6-depth selector (`p6_depth_dyn_retrieval.py`'s frame, reused
  not refit) to this pool: rho(depth, pep_rmsd)=+0.139, p=0.33, also not significant, and
  its top-1 pick (sample #1, rmsd=2.307 Å) is markedly worse than this same seed block's
  own published per-fold result (1.415 Å, from `RESULT_p6_burial_basin200.md`). This is
  consistent with, and likely explained by, the coordinate-reproducibility gap above --
  not evidence the P6-depth selector itself got weaker.
- Pool chemistry: 14/50 chemically intact.

## 7DYN (this run's own 50-sample pool)

- Boltz top-1 = oracle-best, **same sample** (#16): confidence_score=0.9686,
  pep_rmsd=0.317 Å (rank 1/50 by both measures). Spearman(confidence_score, pep_rmsd):
  rho=-0.511, p=0.0001 -- a real, significant relationship. pep_plddt and complex_plddt
  track similarly (rho=-0.488 and -0.524).
- **Caveat that matters**: that sample is chemically broken (`C5-N6` bond 1.066 Å, a real
  peptide bond is ~1.33 Å). Pool chemistry is 1/50 intact -- far worse than 7CIR's 14/50
  in the same run. Confidence found the geometrically best-matching sample, but did not
  flag that it fails basic chemistry; the two checks are answering different questions.

## Bottom line

The confidence pipeline itself is now fixed and working against the real checkpoint.
7DYN shows confidence genuinely tracking accuracy within this block, with a chemistry
caveat on the winning sample. 7CIR shows confidence still uninformative, consistent with
every other reading of this family all session. The seed-equivalence check Saif asked
for as a fallback did not fully hold for 7CIR, which blocks mapping this run's numbers
onto the already-published 0.947/0.824 Å samples specifically -- getting those exact
samples' confidence would need a rerun that reproduces 7CIR exactly (worth trying with a
different GPU/world_size configuration if that number specifically matters), which has
not been attempted.
