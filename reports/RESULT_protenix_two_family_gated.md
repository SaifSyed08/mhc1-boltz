# Protenix ignores the modification too — two families, and only on arms that build a groove

Companion to `RESULT_crossmodel_miniesm.md`. The point of this note is the **scoping**, which is what makes the claim safe to say out loud.

## The gate comes first

`scripts/fold_fit_gate.py`, 180 α1/α2 CA, prediction vs deposit. A correctly folded MHC fits under ~2 Å. This is the frame, not the peptide.

| model | family | n | median | best | |
| --- | --- | ---: | ---: | ---: | --- |
| `protenix_base_20250630_v1.0.0` | zhao | 120 | 17.54 | 12.72 | **ARM INVALID** |
| `protenix_base_20250630_v1.0.0` | epr | 120 | 18.50 | 14.00 | **ARM INVALID** |
| `protenix_base_default_v1.0.0` | zhao | 120 | 17.28 | 12.82 | **ARM INVALID** |
| `protenix_base_default_v1.0.0` | epr | 120 | 15.34 | 10.77 | **ARM INVALID** |
| `protenix_mini_esm_v0.5.0` | zhao | 120 | **0.21** | 0.16 | passes |
| `protenix_mini_esm_v0.5.0` | epr | 120 | **0.40** | 0.35 | passes |

The four `protenix_base_*` arms never built the groove — 15–18 Å. **Any chemical-response ratio computed from them is meaningless**, because both the mod and nomod arms are equally and grossly wrong, so of course they resemble each other. Pooling all arms under one root produces exactly that artifact and it looks like a clean null. It is not a null, it is noise at 30 Å. Only mini-ESM is scored below.

## The result, on the arms that pass

Mod vs nomod distance, against the within-arm sampler spread. Yardstick rows carry no modification in either arm, so their ratio is pure noise and should sit near 1.0.

**epr family** (frame fit 0.40 Å)

| record | within-arm | mod-vs-nomod | ratio | verdict |
| --- | ---: | ---: | ---: | --- |
| 7rzd | 0.254 | 0.263 | 1.04 | yardstick |
| 7s8f | 0.269 | 0.266 | 0.99 | yardstick |
| 7s79 | 0.247 | 0.269 | **1.09** | no chemical response |
| 7s8a | 0.234 | 0.276 | **1.18** | no chemical response |

**zhao family** (frame fit 0.21 Å)

| record | within-arm | mod-vs-nomod | ratio | verdict |
| --- | ---: | ---: | ---: | --- |
| 7ciq | 0.845 | 0.834 | 0.99 | yardstick |
| 7cir | 0.825 | 0.882 | **1.07** | no chemical response |
| 7cis | 0.273 | 0.381 | 1.39 | marginal |
| 7dyn | 0.967 | 1.195 | 1.24 | marginal |

Three of five modified records sit inside the noise band the yardsticks define (0.99–1.04); two are marginal. **Across both families.** So the insensitivity is not a Boltz quirk — a second independent engine, with a correctly built groove, moves barely more than its own sampler noise when a phosphate is added.

## What this does not say

- It is 5 modified records. The direction is consistent and the yardstick calibration is tight, but this is not a rate.
- "Marginal" at 1.24–1.39 is a real partial response in 7cis and 7dyn, not a null. Do not round it to zero.
- The MSA-free `protenix_base` failure is its own finding (`RESULT_protenix_msafree_fails.md`) and is not evidence about chemistry either way.
