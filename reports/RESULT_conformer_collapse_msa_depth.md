# Boltz-1 collapses onto one conformer whatever record it is given, and MSA depth does not relieve it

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

Same checkpoint, same records, same eval path. Depth provenance recovered from
`logs/eval99.3625665/80/99.out` and `logs/eval99.3654434.out`.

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

Limits 3 and 4 mean the depth contrast is **not a clean two-arm experiment**, and
the collapse result does not depend on it: 9/9 and 8/9 are each independently
collapsed.
