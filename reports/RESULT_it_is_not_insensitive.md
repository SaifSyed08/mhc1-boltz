# The model is NOT insensitive to phosphorylation state. Its sensitivity is the wrong SHAPE.

The project's founding premise — "predicts the same conformation regardless of
state" — is **wrong as stated**, and the correction points somewhere more
useful. `scripts/score_state_sensitivity.py`.

## The measurement

7CIQ and 7DYN are the **same peptide sequence** (RRFSRSPIRR) in the same
allele: unphosphorylated, and di-phosphorylated at P4 and P6. So reality says
how far each position moves when the phosphates are added. The model's `none`
and `sep4_sep6` arms are the matching inputs (n=20 each, typing=off). Peptide
Cα, groove-180 frame.

| pos | REALITY (Å) | MODEL (Å) | ratio |
|---|---:|---:|---:|
| P1 | 0.265 | 0.121 | 0.46 |
| P2 | 0.191 | 0.067 | 0.35 |
| P3 | 0.286 | 0.113 | 0.40 |
| **P4** *(phospho)* | **0.298** | 0.145 | 0.49 |
| P5 | 1.433 | 1.128 | 0.79 |
| **P6** *(phospho)* | **5.608** | **1.556** | **0.28** |
| P7 | 3.798 | 1.214 | 0.32 |
| P8 | 1.992 | **2.465** | **1.24** |
| P9 | 1.142 | 0.919 | 0.80 |
| P10 | 0.216 | 0.156 | 0.72 |
| **mean** | **1.523** | **0.788** | **0.52** |

## Three things this says

**1. The model clearly does respond to the modification.** It moves **0.788 Å**
between states against a within-state sampling spread of **0.179 Å** — a factor
of **4.4**. Whatever else is true, "the same conformation regardless of state"
is not an accurate description. *This is the one claim here that does not depend
on the denominator, and it is the one to trust most.*

**2. The response is the wrong shape, not the wrong size.** Overall it is ~52%
of the real movement, which is not catastrophic. But position by position it is
badly distributed: it under-responds by 3–4× exactly where reality moves most
(**P6 0.28, P7 0.32**) and **over**-responds at P8 (1.24). The model spreads a
roughly-correct total displacement across the wrong residues.

**3. At P4, reality barely moves at all — 0.298 Å.** Adding a phosphate at P4
does **not** move the P4 backbone between these two deposits. The real backbone
response to phosphorylation is at **P6 (5.608 Å) and P7 (3.798 Å)**. So the
original framing, "diverges most at the positions of phosphorylation", holds for
P6 and is **false for P4**.

That last point reframes the whole project. Everything I have measured at P4 —
the 2.874 Å phosphorus error, chi1, the restraint arms, the Arg62 story — is a
**side-chain** problem at a position whose **backbone** is essentially
state-independent. That is a real problem, but it is not the insensitivity the
project was named after, and the two should not be conflated again.

## Honest limits, and they matter here

- **The denominator mixes two things.** 7CIQ and 7DYN are different crystals,
  so part of the 5.608 Å at P6 may be crystal-form or packing difference rather
  than a phosphorylation response. The ratios are therefore an *upper bound* on
  how much real movement the model is missing. The model-side numbers and the
  4.4× noise comparison are unaffected.
- **MSA-free.** These are chem-intervention runs, which all ran in
  single-sequence mode. The restraint work (`N_msa 12424`) is a different regime.
- **One state pair, one condition, one seed.** `none` vs `sep4_sep6` at
  typing=off. The other 11 arms and the `prune` condition are not scored here.
- The self-check has teeth: an identical input gives exactly 0.000000 Å and the
  crystal pair gives a non-trivial 1.523 Å mean, so the metric is not inert.
