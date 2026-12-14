> **RETRACTED IN PART 2026-12-14.** The headline evidence here -- omega < 150 deg in 0% of samples
> and CA-CA out of range in 0% -- is CIRCULAR: the rigid plane template sets omega to 180.0 deg and
> CA-CA to 3.804 A, dead centre of the band the check tests. Only the clash rate was ever
> independent. See RETRACTION_geometry_and_specificity_evidence.md.

# Rigid peptide-plane projection on amplified guidance (job 3676830; 5 records, 50 samples, one seed)

**Verdict: p2pl passes the pre-registered geometry/chemistry/gain criteria. The gain survives a
projection that removes the peptide-plane damage. It is NOT clean chemistry: the residue-wide
check (added after the audit) still fails 65% of samples, almost all CA-CB (side chain), which
no projection touches yet. Carry is confirmed as the O-P culprit.**

| arm | omega<150 | CA-CA out | intact /250 | touching C-N out | 7ciq/7cir | 7ciq/7dyn | residue check fails |
|---|---|---|---|---|---|---|---|
| ref w0 (unguided) | 2% | 34% | 85 | 36.5% | 0.131 | 0.200 | 49% |
| ref w2 (unprojected) | 56% | 88% | 20 | 68.8% | 0.438 | 0.321 | 95% |
| p2cn (C-N only) | 58% | 87% | 210 | 0% | 0.424 | 0.327 | 98% |
| p0pl (w0 + plane) | **0%** | **0%** | 161 | 10.3% | 0.131 | 0.216 | 35% |
| **p2pl (w2 + plane)** | **0%** | **0%** | **166** | 2.7% | **0.396** | **0.410** | 65% |
| p4pl (w4 + plane) | 0% | 0% | 167 | 1.3% | 0.243 | 0.624 | 67% |
| p2plr (+ rigid removal) | 0% | 0% | 178 | 1.2% | 0.355 | 0.480 | 58% |
| p2plc (+ carry) | 0% | 0% | 73 | 2.2% | 0.311 | 0.648 | 88% |

Pre-registered, p2pl: omega<=10% PASS (0%); CA-CA<=40% PASS (0%); intact>=60% PASS (66%); touching
C-N<=10% PASS (2.7%); gain >=0.285 / >=0.261 PASS (0.396 / 0.410). Specificity (>=2.0): not yet
recomputed from this output. p0pl matches ref w0 on gain (0.131 vs 0.131, 0.216 vs 0.200) so the
projection is harmless alone, and it IMPROVES unguided geometry (omega 2%->0%, CA-CA 34%->0%).
Plane projection also fixes N-CA/CA-C at the modified residue (75%/63% failing under p2cn -> 1%).

* Carry confirmed harmful even alone: p2plc O-P failing 59%, CB-OG 77%, P-O 35-44%, intact 73/250.
  Rigid removal alone (p2plr) is benign (intact 178, residue 58%) with a mixed gain effect
  (7cir 0.396->0.355, 7dyn 0.410->0.480). Consistent with the audit's runaway explanation.
* w=4 + plane: 7ciq/7dyn gain 0.624 but CB-OG fails 33%, OG-P 11%: chemistry degrades with w.
* Remaining defect: CA-CB (58% at p2pl; 27% already at p0pl vs 22% unguided) and CB-OG (12%).
* Controls still move under guidance (7s8f/7s8a -0.106, 7s7e/7s7f -0.117).
Limits: 5 records, one seed, ungated numbers primary (gated tables asymmetric, see errata), intact
and residue checks are my own bands, validated on 5 crystals only.
