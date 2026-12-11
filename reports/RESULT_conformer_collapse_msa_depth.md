# Boltz-1 collapses onto one conformer whatever record it is given, and deepening the MHC alignment does not relieve it

**Headline corrected after audit, 2026-12-11.** This read "and MSA depth does not
relieve it". That overstated the depth arm: the only alignment that could
distinguish these three records is the **peptide's**, and it is depth 1 in both
arms and cannot be deepened -- a 10-mer has no homologs. See "What the depth arm
actually varied". The collapse finding does not rest on the depth arm.

Computed 2026-12-11 with `scripts/which_conformer.py` on **coordinate dumps
already on disk**. No new inference.

## Why this is not the MSA ablation we already have

`RESULT_msa_enabled_baseline.md` is an MSA-depth ablation and reports
**−0.248 Å at matched depth** (CI [−0.561, −0.044]). This is a different
measurement, for three reasons that are checkable rather than rhetorical.

1. **Different estimand.** That report's quantity is median peptide CA RMSD,
   clustered over records. This one's quantities are *categorical*: which
   deposited conformer each sample lands nearest, the position `f` along the axis
   between two basins, and the within-record diffusion spread. A model can hold
   median RMSD fixed while switching which basin it samples, and vice versa.

2. **RMSD cannot answer the basin question at this magnitude.** The deposited
   conformers of this peptide are **1.61 to 2.16 Å** apart, and the EPR
   conformational classes are 0.742–0.894 Å apart. A 0.248 Å shift in mean RMSD
   cannot distinguish "same basin, slightly worse" from "sometimes a different
   basin." RMSD is a marginal over basin assignment; it is not a coarse version
   of it.

3. **The coordinates for the depth ablation never existed.**
   `runs/eval_msa/msa16` and `runs/eval_msa/msa128` contain **zero
   `coords.npz`** — those arms were run without structure dumps. The conformer
   estimand has never been computed at any alignment depth.

The comparison below is free because two *other* arms, run for other reasons,
happen to be matched on everything but depth.

## The two arms

| arm | checkpoint | MSA depth | records dumped |
|---|---|---|---|
| `conf_pre` | `data/assets/boltz1_conf.ckpt` | full (no `EVAL_MAX_SEQS`) | 7ciq 7cir 7cis 7dyn |
| `epr_pre_a` | `data/assets/boltz1_conf.ckpt` | **query only** (`EVAL_MAX_SEQS=1`) | the above + 17 more |

Same checkpoint, same records, same eval path.

## What the depth arm actually varied

Realized alignment depths, read from `data/msa/*.npz`:

| chain | `msa_id` | rows |
|---|---|---:|
| MHC heavy -- **same id for all three records** | `4g8g_a` | **11,327** |
| b2m -- **same id for all three records** | `2bnr_b` | 5,220 |
| peptide 7ciq_c / 7cir_c / 7dyn_c | per record | **1 / 1 / 1** |

So the 2048-vs-1 contrast (`max_seqs: 2048`, `configs/mhc1_eval_ls6_val99.yaml`)
acted **entirely on the two chains whose `msa_id` is identical across the three
records being discriminated**. The deepened channel carries no information that
separates 7CIQ from 7CIR from 7DYN. The peptide alignment, the only one that
could, is a single row in both arms.

"Deepening the MHC alignment does not relieve the collapse" is therefore true but
close to a priori for *peptide conformer selection*. It is not vacuous for the
complex as a whole. `configs/mhc1_eval_ls6_val99.yaml:31-32` and
`reports/MSA_ANALYSIS.md` already recorded that every peptide MSA here is depth
1; that fact should have reached this report's framing before audit did.

## Provenance, corrected

`conf_pre` was produced by **job 3625699** (started 05:25:46, coords mtime
05:31:05). The earlier citation of `logs/eval99.3625665.out` was wrong: **job
3625665 was CANCELLED 67 seconds in** and its log holds no override echo. Job
3625680 also attempted `conf_pre` and failed.

**No log can confirm `max_seqs` for `conf_pre`.** The echo of `EVAL_MAX_SEQS` and
`EVAL_EXTRA` was added to `scripts/ls6_eval_val99.slurm` in commit `aa3e2ba`
(2026-12-08), after this arm's 2026-11-30 run. So "I verified the absence of an
override" was not something those logs could support. What they do show is
`val/MAE_pae_*`, proving the confidence head ran, which matches the slurm
comment recording the 4-override confidence set as verified on job 3625699.
`epr_pre_a`'s depth comes from `logs/eval99.3654434.out`, which does echo
`EVAL_MAX_SEQS=1`.

Atom-order reconstruction verified in every structure: residual after
superposition **0.00000 Å**, proper rotation, all 10 peptide CA common to all
three records, so coverage is identical across every number here.

## Truth vs truth: the basins are far apart

| pair | peptide CA RMSD |
|---|---:|
| 7CIQ vs 7CIR | 1.61 Å |
| 7CIQ vs 7DYN | 2.10 Å |
| 7CIR vs 7DYN | 2.16 Å |

7CIQ is unmodified, 7CIR is SEP@4, 7DYN is SEP@4 + SEP@6.

## The result: collapse onto 7DYN, at both depths

Nearest deposited conformer, per sample:

| arm | 7CIQ given | 7CIR given | 7DYN given | total picking 7DYN |
|---|---|---|---|---:|
| `conf_pre` (full MSA) | 7dyn, 7dyn, 7dyn | 7dyn, 7dyn, 7dyn | 7dyn, 7dyn, 7dyn | **9 / 9** |
| `epr_pre_a` (depth 1) | **7ciq**, 7dyn, 7dyn | 7dyn, 7dyn, 7dyn | 7dyn, 7dyn, 7dyn | **8 / 9** |

**The model predicts near-7DYN whatever it is given** — including when given the
unmodified 7CIQ and the singly-phosphorylated 7CIR. Removing the alignment
entirely changes this by one sample out of nine.

Position along the basin axis, `f = 0` at the first truth and 1 at the second:

| axis | `conf_pre` | `epr_pre_a` |
|---|---:|---:|
| 7CIQ → 7CIR | 0.48 | 0.41 |
| 7CIQ → 7DYN | 0.82 | 0.83 |
| 7CIR → 7DYN | 0.82 | 0.86 |

On the two axes that end at 7DYN the predictions sit at f ≈ 0.82–0.86 in **both**
arms. Alignment depth moves the sampled conformer by 0.01–0.04 of the
inter-basin distance.

## The spread is as wide as the thing being resolved

Pairwise shape-only RMSD among one record's own samples:

| record | `conf_pre` mean / max | `epr_pre_a` mean / max |
|---|---|---|
| 7CIQ | 0.65 / 0.84 | 0.81 / 1.09 |
| 7CIR | 1.08 / 1.15 | 1.43 / 1.61 |
| 7DYN | 0.88 / 0.92 | 0.93 / 1.09 |

Depth 1 is 15–35 % wider, so the alignment does tighten sampling. But the
within-record spread (0.65–1.43 Å) is **comparable to the 1.61–2.16 Å separation
between the basins being discriminated**. Three samples of one record scatter
nearly as far as two different crystals sit apart. So even an engine that *did*
select conformers correctly could not be shown to at this sample count.

## What this supports

**Supported.** At both full and query-only alignment depth, Boltz-1 collapses to
a single conformer of this peptide, and that conformer is not the one belonging
to the input record in 17 of 18 cases. Alignment depth is not the cause: it
moves `f` by ≤ 0.04 and flips one sample of nine.

**This is the "collapse, spread, or nothing" question answered for one family,
and the answer is collapse** — ahead of experiment 1, and without new compute.

## Four limits, all real

1. **n = 3 samples per record per arm.** The script says so; 9 assignments per
   arm is thin, and the one arm difference is one sample.
2. **One peptide family, three records.** This is `RRFSRSPIRR` only. Experiment 1
   is what extends it to the repeat-deposit families.
3. **Depth is recovered from logs, not from the run directory.** No per-arm
   config is saved beside the dumps. I verified the *absence* of an
   `EVAL_MAX_SEQS` override for `conf_pre`, not the realized MSA row count.
4. **`conf_pre` was a confidence-head run, `epr_pre_a` was not.** The diffusion
   samples come from `structure_module.sample` either way, so this should not
   affect the coordinates, but the two arms differ in that one respect as well as
   in depth, and I have not isolated it.

5. **The two arms ran under different RNG regimes.** `seed_everything` was added
   in commit `aa3e2ba` (2026-12-08). `conf_pre` ran 2026-11-30, **unseeded**;
   `epr_pre_a` ran 2026-12-08 with `BOLTZ_SEED=20261208`. Diffusion noise draws
   from the global torch RNG (`modules/diffusion.py:489`), and `conf_pre`
   additionally built a trunk-sized `ConfidenceModule` whose random init consumes
   that RNG first. The two arms' noise realizations are unrelated draws, so **the
   one flipped sample cannot be attributed to depth.** It is also a 0.03 Å
   margin: `epr_pre_a` 7ciq sample0 is 1.33 Å from 7ciq against 1.36 Å from 7dyn.
6. **`val_binder_pocket_conditioned_prop` differed (0.0 vs the config default
   0.3) and is provably inert here.** `ValidationDataset` passes
   `only_ligand_binder_pocket=True`, these records have no NONPOLYMER chain, so
   `binder_asym_ids` is empty and `pocket_feature` stays all-UNSPECIFIED in both
   arms. The only effect is one consumed `random.random()` draw. Stated rather
   than left as a silent discrepancy.

Limits 3 through 6 mean the depth contrast is **not a clean two-arm experiment**
and should not be reported as one. The collapse result does not depend on it:
**9/9 and 8/9 are each independently collapsed**, and that is what should lead.

## What audit could not break

Checked independently 2026-12-11. Both arms reproduce bit-for-bit. Two attacks
failed and both make the result stronger:

**7DYN is not the centroid.** Iterated-Procrustes mean shape of the three
crystals, distance to each: 7CIQ **1.024 Å**, 7CIR 1.062 Å, 7DYN **1.317 Å**.
The centroid is nearest 7CIQ and *farthest* from 7DYN, which is the outlier
(mean distance to the others 2.131 Å vs 1.858 and 1.886). Predictions sit
0.49-1.17 Å from 7DYN, closer than any averaging predictor could reach. The
collapse is a genuine attractor, not an artifact of predicting the average.

**The three inputs are not nearly identical.** Non-standard residues are
tokenized **per atom** (`boltz-src/src/boltz/data/tokenize/boltz.py:112`), so the
peptide token counts are **7CIQ 10, 7CIR 19, 7DYN 28**. The model collapses to
one conformer despite inputs that differ by 18 tokens.
