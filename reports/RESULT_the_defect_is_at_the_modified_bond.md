# The peptide-bond defect sits at the modified residue's own bonds

**Status 2026-12-13: measured, zero GPU, from dumps already on disk. Replicated
across two independent arms. Not audited. Nothing sent to Ernest or Dima.**

## The claim

> **Peptide bonds that touch a modified residue fall outside the covalent window
> about ten times as often as peptide bonds in the same records that do not —
> 31.7% against 2.9% — and no record shows the reverse. Paired by record: 7 of 8
> worse at the modified site, 0 better, 1 tied, exact sign test p = 0.0156, in
> both the pretrained and the fine-tuned arm.**

`scripts/score_backbone_defect.py`, `scripts/check_chem_validity.py --dumps`.
Window 1.20–1.45 Å, imported from the gate rather than restated. A bond length
is set by chemistry, not conformation, so a deviation here is a defect and never
a pose.

## Why it was not visible before

The chemical-validity gate only read `.pdb`, which is what `boltz predict`
writes. The training/validation path writes `coords.npz`, which carries
coordinates and no atom names, so **every arm run through
`ls6_eval_val99.slurm` was ungateable** — including every arm this project's
conformational results rest on. Extending the gate took one loader; it reuses
`score_phosbench.Rec` for identity, including its mask remap and its
rigid-superposition order check, and reuses `violations()` unchanged so there is
one predicate.

First thing it printed: `epr_pre_a` is **34/63 samples chemically intact**,
`epr_ft_a` **42/63**.

## The contrast, and the two nulls it needs

| class | definition |
|---|---|
| `touching` | residue *i* or *i+1* is modified (SEP/TPO/PTR/OSE/E7P) |
| `distant` | neither is, **in a record that has a modification** |
| `control` | neither is, in a record with **no** modification at all |

Both nulls are load-bearing. `touching` vs `control` alone would confound "next
to a modification" with "in a phosphopeptide". `touching` vs `distant` is within
one record, so allele, resolution and crystal quality cancel.

**epr_pre_a** (pretrained, 21 records, 8 with a modification, 3 samples each):

| class | n bonds | mean | min | max | out of window |
|---|---:|---:|---:|---:|---:|
| touching | 60 | 1.305 | 0.867 | 1.560 | **19 (31.7%)** |
| distant | 138 | 1.330 | 1.174 | 1.477 | 4 (2.9%) |
| control | 291 | 1.324 | 1.156 | 1.496 | 14 (4.8%) |

**epr_ft_a** (fine-tuned, same records):

| class | n bonds | mean | min | max | out of window |
|---|---:|---:|---:|---:|---:|
| touching | 60 | 1.318 | 0.956 | 1.545 | **16 (26.7%)** |
| distant | 138 | 1.321 | 1.109 | 1.450 | 4 (2.9%) |
| control | 291 | 1.316 | 1.120 | 1.447 | 5 (1.7%) |

### Paired by record, which is the honest unit
Those bucket counts are **not** 60 independent observations: three samples of one
record are repeats of one draw. Quoting a rate over them would repeat the error
of reading an aggregate over a set that is mostly controls. So each record
contributes its own two rates and the test is over records.

| record | touching | distant | delta |
|---|---:|---:|---:|
| 7cir | 0.500 | 0.095 | +0.405 |
| 7cis | 0.333 | 0.000 | +0.333 |
| 7dyn | 0.500 | 0.133 | +0.367 |
| 7rzj | 0.500 | 0.000 | +0.500 |
| 7s79 | 0.167 | 0.000 | +0.167 |
| **7s7d** | **0.000** | **0.000** | **+0.000** |
| 7s8a | 0.167 | 0.000 | +0.167 |
| 7s8e | 0.167 | 0.000 | +0.167 |

Mean delta **+0.263**; **7/8 worse, 0 better, 1 tied**; exact sign test over the 7
non-tied records **p = 0.0156**. The fine-tuned arm gives the identical pattern,
mean +0.216, 7/8, p = 0.0156.

**p = 0.0156 is the floor for n = 7.** The result is as strong as eight records
permit and cannot be improved by drawing more samples — only by more records.

The single exception is worth naming rather than burying: **7s7d is O-sulfo-serine
(OSE), not a phosphate**, and it is exactly 0.000 in both arms. One record, so it
is a lead and not a finding.

## What it is NOT

**Not the leaving-atom bug.** That acts at parse time in `data/parse/schema.py`,
and the eval path never calls it — `data/module/training.py` loads the
preprocessed npz, which `scripts/retype_processed.py` documents as carrying no
OXT at all. `BOLTZ_DROP_LEAVING_ATOMS` cannot explain any of this, and I
initially mis-attributed it to that bug before checking the path.

**Not the token-collapse defect either.** That one detaches the phosphate
(OG–P 3.9–4.2 Å, 120/120) and only arises when a residue is typed `is_standard`.
These arms are untyped. This is a *backbone* defect in the default configuration.

**Not a phosphopeptide-wide effect.** The `distant` bonds inside the very same
records are clean at 2.9%, which is the whole point of carrying that null.

## Why this matters beyond chemistry

Two things.

**1. It contaminates the conformational statistics.** Roughly 30% of the samples
at the site of interest are not molecules there. Any statistic computed over all
samples is partly a statistic about broken geometry — and this project has
already retracted a headline for comparing broken structures against intact ones
(`RESULT_phosphorylation_breaks_the_backbone.md`). **The state-contrast numbers
should be recomputed restricted to samples that pass the gate**, and the
unrestricted and restricted versions reported together. Not yet done.

**2. It gives the atom-typing fix a second, independent axis.** Upstream types
*every* atom token of a non-standard residue `unk` and never reads the residue's
own `res_type` (`RESULT_identity_xor_geometry.md`). A modified residue therefore
has no residue-level identity prior for its backbone — and the bonds at its
boundary are exactly where the absence of such a prior would bite. The locality
of this defect is what that account predicts.

So `patches/atom_parent_typing.py` now has a **pre-registered chemistry
prediction, separate from its conformational one**: supplying parent identity
while keeping per-atom tokens should lower the `touching` rate toward the
`distant` rate, and the `sham` arm (wrong parent, identical atom list and
tokenisation) should not. A conformational effect and a chemistry effect pointing
the same way would be a far stronger result than either alone — and the chemistry
axis is the more decisive of the two, because its null is a covalent bond length
rather than a crystal comparison.

## Limits
* 8 records with a modification, 3 samples each, one peptide family plus the
  Zhao records. The sign test is at its n-floor.
* `7s7f` was skipped in both arms: no `data/processed/structures/7s7f.npz` on
  this machine. 21 records, 20 scored.
* The *direction* of the deviation is not uniform — 7dyn C4–N5 is short (1.098 Å)
  while 7rzj C4–N5 is long (1.449 Å). "Out of window" pools both, and a
  mechanism would have to account for the sign.
* These are the EPR-family arms at 3 samples, not the 21-record / 10-sample
  benchmark. **`runs/eval_val99/pb_off` has not been gated yet**, and it is the
  arm every current conformational claim rests on.
