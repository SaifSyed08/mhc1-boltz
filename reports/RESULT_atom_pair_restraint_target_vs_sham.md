# The first literal atom-pair distance restraint on Boltz-1's native path: preserves validity, does not move state selection

2026-12-21. Jobs: equivalence 3699280 (patch state `targetdist`, confirmed bitwise
identical to baseline when unset, max|diff|=0.0 both records), target 3699354, sham
3699355. Checkpoint `zeroshot_4nny-4nnx_s20261214`, seed 20261216, n=50, keyed noise,
native potentials on, `guidance_update: true` (`mhc1_eval_cirdyn_s50_guid.yaml`).

This is the first time this project has given Boltz-1 a real, user-specified atom-pair
distance restraint (P4's phosphate O1P ↔ Arg62 NH1), rather than relying on the generic
automatic potentials — directly answering `RESULT_phosphate_is_controllable.md`'s finding
that "Boltz-1 v1.0.0 exposes no user-facing atom-pair distance restraint" by building one.

## Arms, matched on everything except the restraint window

| arm | restraint window | chem intact | B1 (AA<AB) | mean A→A | best-of-50 vs A |
|---|---|---:|---:|---:|---:|
| baseline (no restraint) | — | 14/50 | 6/50 = 0.120 | 2.322 | 1.415 |
| **target** | 6.25–7.25 Å (crystal-consistent) | **14/50** | **3/50 = 0.060** | 2.308 | 1.447 |
| **sham** | 2.83–3.83 Å (wrong, too tight) | **7/50** | **3/50 = 0.060** | 2.309 | 1.449 |

## None of this clears significance at n=50, stated plainly

Fisher's exact, two-sided: target vs. sham on B1, p=1.0 (identical counts, 3/50 each).
Target vs. baseline on B1, p=0.49. Target vs. sham on chemical validity, p=0.14 (OR 2.4,
suggestive, not confirmed). **Nothing here is a demonstrated effect; it's a directional
read on an experiment too small to resolve its own question**, same caveat every B1 number
in this project already carries at n=50.

## What the directional read says, with the caveat attached

1. **State selection does not move, and target does not beat sham.** Both restrained arms
   land at identical B1 = 0.060, both numerically below baseline's 0.120. The restraint's
   actual content — pulling toward the crystal-consistent window vs. an arbitrary wrong one
   — makes no detectable difference to which state gets selected. This extends tonight's
   earlier finding (native potentials perturb coordinates substantially without redirecting
   selection) to a restraint built specifically to fix the one thing the native potentials
   structurally could not: pulling two atoms apart, not just enforcing an upper bound.
2. **Content does matter for chemical validity, directionally.** Target preserves the
   baseline's intact rate exactly (14/50, unchanged). Sham — forcing the phosphate 3-4 Å
   closer to Arg62 than it belongs — roughly halves it (7/50). This is the expected
   mechanical story (an unphysically tight pull should strain nearby geometry) and the
   direction is right, but p=0.14 at this n is a trend, not a result.
3. **Contrast with the Protenix finding, stated honestly.** `RESULT_phosphate_is_
   controllable.md` found content-vs-presence mattered for phosphate POSITION error on a
   different engine (v2 vs sham, −0.778 Å, Holm p=0.0028). Here, on Boltz-1's own path, the
   same target-vs-sham contrast shows no analogous separation on the metric that matters for
   this project (state selection, B1) — only a non-significant hint on validity. The two
   results are not in conflict (different engines, different endpoints) but they do not
   transfer: a restraint that moved Protenix's phosphate error did not move Boltz-1's state
   call.

## What this means for tomorrow, stated for the record

The literal version of Ernest's ask — build the restraint for real, by any means — is now
done, verified, and run. The honest answer it produced is the same one the automatic
potentials gave earlier tonight: **Boltz-1 can be perturbed at this residue pair without
its state selection moving.** A larger N could in principle resolve whether the B1
numbers here (6 vs 3 vs 3 of 50) are real or noise; at n=50 per arm, they are not
distinguishable from each other by Fisher's exact test, and should not be presented as
if they were.

## Reproduce

```
BOLTZ_TD_PAIRS=3126:511 BOLTZ_TD_LOWER=6.253 BOLTZ_TD_UPPER=7.253 BOLTZ_EVAL_POTENTIALS=1 \
CAPEVAL_CONFIG=../configs/mhc1_eval_cirdyn_s50_guid.yaml CAPEVAL_IDS=data/processed/cirdyn_ids.txt \
CAPEVAL_PAIRS=7cir:7dyn CAPEVAL_KEYED=1 CAPEVAL_SUFFIX=_td_target_20261216 \
CAPEVAL_ARMS=zeroshot_4nny-4nnx_s20261214 sbatch -p gpu-a100-dev scripts/ls6_captest_eval.slurm
# sham: BOLTZ_TD_LOWER=2.834 BOLTZ_TD_UPPER=3.834, CAPEVAL_SUFFIX=_td_sham_20261216
```
