# C-N bond projection on amplified contrast guidance (job 3676677; 5 records, 50 samples)

**Verdict: on the criteria written before the run, C-N projection (p2cn) and C-N+N-CA+CA-C
projection (p2bb) PASS all three. A geometry check added AFTER seeing the data (calibrated on the
crystals: 0 flags) says the structures are still not valid, because amplified guidance twists
the peptide plane and distorts CA-CA spacing, which the projection does not touch. No
"conformational gain with preserved chemistry" claim is made.**

## Pre-registered criteria (script header, before any arm ran)
| criterion | p2cn | p2bb | p2all (rigid+carry+proj) | p2rc (rigid+carry, no proj) |
|---|---|---|---|---|
| (1) touching C-N out of window <= 10% (unprojected w=0: 36.5%) | **0.0%** | **0.0%** | 0.0% | 68.2% |
| (1) intact samples >= 30% (w0 34%, w2 8%) | **84%** (210/250) | **82%** | 44% | 5% |
| (2) 7ciq/7cir ungated proj >= 0.285 (w0 0.131, w2 0.438) | **0.424** | **0.423** | 0.260 FAIL | 0.260 |
| (2) 7ciq/7dyn ungated proj >= 0.261 (w0 0.200, w2 0.321) | **0.327** | **0.335** | 0.644 | 0.656 |
| (3) |dpred| resp/ctrl >= 2.0 (w0 3.26, w2 2.90) | **2.87** | **2.84** | 3.07 | 3.09 |

Projection alone (p0cn, w=0) is harmless: 7ciq/7cir 0.129 vs 0.131, 7ciq/7dyn 0.198 vs 0.200,
intact 96%. The remaining intact failures are phosphoester O-P, not C-N.

## Gated (both members chemically intact), now with real counts
| pair | p0cn (projection alone) | p2cn | sign p | kept |
|---|---|---|---|---|
| 7ciq/7cir (post) | 0.147 (8% of crystal) | **0.422 (23%)** | 0.0002 | 31/50 |
| 7ciq/7dyn (post) | 0.290 (13%) | **0.401 (17%)** | 0.0003 | 27/50 |
| 4nny/4nnx (train) | 0.891 (53%) | 1.220 (72%) | <0.0001 | 24/50 |
Before this, 7ciq/7dyn had NO gated pair at any w. The gain over projection-alone is +0.28 A and
+0.11 A on the post-cutoff pairs. Controls still move more with guidance (7s7e/7s7f -0.034 -> -0.132,
7s8f/7s8a -0.021 -> -0.064): specificity falls from 3.4x to 2.8x but stays above the bar.

## What the pre-registered gate does not see (POST HOC, flagged as such)
`scripts/check_backbone_geometry.py`, calibrated on the crystals first (0 flags in every category).
Share of samples with any flagged item, records 7cir/7dyn/4nnx:

| arm | omega < 150 deg | angles | CA-CA out of 3.6-4.0 | clashes < 2.2 A |
|---|---|---|---|---|
| typing_off (unguided) | 1% | 88% | 23% | 74% |
| ref5_w0 | 2% | 97% | 34% | 77% |
| bp_p0cn | 2% | 94% | 32% | 77% |
| ref5_w2 (unprojected) | **56%** | 100% | **88%** | 71% |
| bp_p2cn | **58%** | 100% | **87%** | 71% |
| bp_p2bb | 48% | 100% | 80% | 71% |
Unmodified records, unguided: omega 0%, angles 66%, CA-CA 2%, clashes 75%.
* Raw Boltz-1 samples without steering already carry angle and clash deviations on ALL records;
  that is a baseline property, not a phospho one. Phospho records add CA-CA distortion (23% vs 2%).
* **Amplification twists the peptide plane (omega 2% -> 58%) and distorts CA-CA spacing (32% -> 87%).
  C-N projection does not touch either.** The gate's "intact" therefore overstated validity.

## The carry and rigid removal: neither helps as built
* **Your premise (phosphate left behind) is not borne out in the final structures.** Without the
  carry, O-P at w=2 is fine: median 1.63 A, 6-12% above 1.75 A (baseline 0-2%).
* **The carry made it catastrophically worse**: O-P max 37 A, 42-51% outside the window. It moved
  exactly the right atoms (4 per record, 8 for 7dyn; all resolved to OG at 1.7-2.8 A) and the toy
  test passes, so the cause is unknown. Rigid removal and carry were switched on together, so
  they are not separated. A split test (rigid only, carry only) is queued.
* Rigid removal shifted 7ciq/7cir DOWN (0.424 -> 0.260) and 7ciq/7dyn UP (0.327 -> 0.656) with
  the carry: not a clean effect either way.
* The earlier measurement still stands: 87% of the delta is rigid at sigma >= 30, ~1.5% at 3-30.

## Limits
5 records, 3 responsive pairs, one seed set; gated n 24-31 per cell; thresholds for the geometry
flags are generic bands, validated only against 7 crystals; controls move more under guidance.

## Next
Constrain what amplification actually breaks: a rigid peptide plane (CA(i), C(i), O(i), N(i+1),
CA(i+1) with fixed 1-2 and 1-3 distances, which enforces trans omega, the angles and CA-CA at
once), then re-test whether the gain survives. Split rigid vs carry in parallel.
