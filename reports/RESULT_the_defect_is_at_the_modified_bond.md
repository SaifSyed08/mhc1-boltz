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

## Replicated on the benchmark arm, at larger n

`runs/eval_val99/pb_off` — the 21-record, 10-sample arm that **every current
conformational claim in this project rests on**.

**115/210 samples chemically intact. 55%.**

| class | n bonds | mean | out of window |
|---|---:|---:|---:|
| touching | 240 | 1.341 | **72 (30.0%)** |
| distant | 690 | 1.323 | 35 (5.1%) |
| control | 840 | 1.329 | 29 (3.5%) |

Paired by record, 11 records carrying a modification:

| record | touching | distant | delta |
|---|---:|---:|---:|
| 3fqu | 0.350 | 0.083 | +0.267 |
| 3fqx | 0.450 | 0.000 | +0.450 |
| 4nnx | 0.300 | 0.050 | +0.250 |
| 4no2 | 0.200 | 0.100 | +0.100 |
| 4no3 | 0.300 | 0.067 | +0.233 |
| 5ieh | 0.300 | 0.050 | +0.250 |
| 7cir | 0.500 | 0.086 | +0.414 |
| 7dyn | 0.450 | 0.020 | +0.430 |
| 7rzj | 0.150 | 0.033 | +0.117 |
| 7s7f | 0.100 | 0.000 | +0.100 |
| 7s8a | 0.050 | 0.033 | +0.017 |

Mean delta **+0.239**; **11/11 worse at the modified site, 0 better, 0 tied**;
exact sign test **p = 0.0010**, again the floor for n = 11. Seven peptide
families, several alleles, 10 samples each — an independent replication of the
EPR-arm result rather than a re-reading of it. Note that 7s7d, the OSE record
that tied in the EPR arms, is not in this split; 7s8a, the weakest delta here
(+0.017), is the one that most nearly repeats it.

## What the gate does to the conformational claims

This is the part that matters, and it is not good news for the measurement.
`score_state_contrast.py --chem-gate` keeps only samples where **both** members
of a pair pass, since a paired difference needs both:

| pair | regime | mean proj | recovered | valid pairs |
|---|---|---:|---:|---:|
| 4nny/4nnx | responsive | **0.852** | **50.2%** | 3/10 |
| 7ciq/7cir | responsive | 0.084 | 4.6% | 2/10 |
| 4no0/4no2 | responsive | 0.079 | 3.1% | 4/10 |
| 3fqt/3fqu | marginal | −0.066 | −8.8% | 3/10 |
| **7ciq/7dyn** | **responsive** | — | — | **0/10** |
| 3fqw/3fqx | — | — | — | 1/10 |
| 5iek/5ieh | — | — | — | 1/10 |

Three things follow.

**1. The one success is real.** 4NNY/4NNX gives 0.852 gated against 0.872
unrestricted, 50.2% against 51.3%, 3/3 positive. The single pair that recovers
its displacement is **not** an artifact of broken geometry. That is the most
reassuring number in this file.

**2. The headline target cannot be scored at all.** 7ciq/7dyn has **zero**
chemically valid sample pairs out of ten. Every statement this project has made
about 7DYN's state contrast — including the baseline "recovers 0.4% of its
2.314 Å displacement" — was computed over structures that are not molecules at
the site in question. The number may well survive a valid-sample recomputation;
the point is that it has never been tested on one. 7dyn is doubly
phosphorylated (P4 and P6), so it has the most bonds touching a modification and
the lowest chance of a clean draw — **the system chosen as the headline is the
one where the model's covalent geometry fails most often.**

**3. Ten samples is not enough to run this analysis.** At roughly 55% survival
per structure, both members passing is ~30%, and a pair needs several. The
surviving counts of 2–4 drive every sign test to p ≥ 0.25 by construction, so the
gated analysis is underpowered *by design*, not by result. The remedy is sample
count, not a cleverer statistic: **50 samples per record** would leave ~15 valid
pairs. That is the single most important change to make to the run protocol, and
it applies to the keyed-noise arms now finishing, which were submitted at 10.

Both versions must be reported together from here on. The scorer prints which
sample set it used at the top of its output rather than leaving it implicit.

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
