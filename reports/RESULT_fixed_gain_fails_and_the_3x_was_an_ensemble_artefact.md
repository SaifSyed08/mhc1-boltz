# A fixed 3x gain makes every pair worse, and the "3x under-production" was an ensemble artefact

Date: 2026-12-15. `fullvector_error.py` with `--alpha 3.0`, arm `bp_r0`, 50 samples per record.
Deployable and oracle results are separated throughout and never mixed.

## Provenance correction, and it changes a number I reported

I previously scored these arms with `--unpaired`, on the assumption they were not run with
keyed noise. **They were.** The original job logs say so directly:

```
logs/rpilot.3677869.out  (bp_r0)     [keyed] atom-identity-keyed noise ON: 3200 atoms, seed=20261208, all keys distinct
logs/ppilot.3676830.out  (bp_p0pl)   [keyed] atom-identity-keyed noise ON: 3136 atoms, ...
logs/bpilot.3676677.out  (bp_p2all)  [keyed] atom-identity-keyed noise ON: 3136 atoms, ...
```

`ls6_resid_pilot.slurm` sets `BOLTZ_KEYED_NOISE=1` explicitly. Sample k of each record shares
its noise draw, so per-sample pairing is legitimate and is what should have been used.
`bon_coords_s1` has no job log on disk and its provenance remains unverified; it is excluded
here rather than assumed either way.

**The correction.** I reported `alpha* = 3.2-3.4` and said the model under-produces the
differential by about 3.4x. That was computed on MEAN predictions. Per sample, the optimum is:

```
 pair          a*        pair          a*
 7cir:7dyn   1.916      4nny:4nnx    1.541
 7ciq:7dyn   1.335      7s8f:7s8a   -0.052   (control)
 7ciq:7cir   0.629      7s7e:7s7f   -0.115   (control)
```

Nothing like 3. The ensemble MEAN differential is about three times too small, but individual
samples produce differentials of roughly the right magnitude pointing in scattered
directions, which partially cancel on averaging. **So the deficit is directional coherence
across samples, not a uniform gain deficit** — and that distinction is exactly what the fixed
gain test exposes.

## A fixed 3x gain, applied to every pair alike, fails

RMS error in Å per atom. `rms_zero` is the error of predicting no change at all.

| pair | rms_zero | **rms a=1** | **rms a=3** | *rms ORACLE* | cos | a* | a=3 vs a=1 |
|---|---|---|---|---|---|---|---|
| **7cir:7dyn** (clean) | 2.534 | **2.129** | 2.542 | *1.905* | 0.598 | 1.916 | **worse** |
| 7ciq:7dyn | 2.314 | 2.209 | 2.394 | *1.974* | 0.311 | 1.335 | n.r. |
| 7ciq:7cir | 1.843 | 1.894 | 2.745 | *1.734* | 0.172 | 0.629 | **worse** |
| 4nny:4nnx | 1.698 | **0.980** | 1.820 | *0.820* | 0.866 | 1.541 | **worse** |
| 7s8f:7s8a (control) | 0.290 | 0.436 | 0.966 | *0.287* | -0.062 | -0.052 | **worse** |
| 7s7e:7s7f (control) | 0.143 | 0.259 | 0.616 | *0.139* | -0.114 | -0.115 | **worse** |

**Five of six resolve as worse and the sixth is unresolved. Nothing improves.** The
intervention is refuted as a deployable method.

**The controls are the sharpest argument against it.** 7s8f:7s8a and 7s7e:7s7f are pairs
where the crystals barely move (rms_zero 0.290 and 0.143 Å). The model correctly predicts
almost nothing there — cos near zero, a* near zero. A fixed global gain has no way to know
that and amplifies the noise anyway, tripling their error (0.436 → 0.966, 0.259 → 0.616).
Any gain control that is not conditioned on whether the peptide should move at all will do
this.

## Oracle, stated separately and not quotable as a method

The ORACLE column rescales by the per-pair least-squares optimum computed **from the crystal
being scored**. It is an upper bound on what any gain control could achieve, not a result:

* clean pair 2.129 → *1.905* (10.5% better)
* 4nny:4nnx 0.980 → *0.820* (16.3%)
* 7ciq:7cir 1.894 → *1.734* (8.4%)

Even with the answer in hand, perfect per-pair gain buys 8-16%. That is the ceiling, and it
is small. Gain is not where the remaining error lives.

## What survives

The packing conclusion survives the correction, under the stricter paired analysis:

* On the controlled contrast **7CIR→7DYN** the model beats the zero-motion null
  (2.129 < 2.534) with cos 0.598.
* On **7CIQ→7CIR** it does not (1.894 > 1.843) with cos 0.172 — worse than saying nothing
  changed.
* 4nny:4nnx remains the best pair in the set (0.980 vs 1.698, cos 0.866), as expected for
  training data.

## Still to run

Direct guidance with 7CIR as the reference instead of 7CIQ (`RESID_PAIRS=7dyn:7cir`, arms
cirref0/2/4) is queued as job 3683578; `ls6_resid_pilot.slurm` previously hard-coded
`7dyn:7ciq`, so every guidance arm on disk is referenced to the contaminated crystal.
