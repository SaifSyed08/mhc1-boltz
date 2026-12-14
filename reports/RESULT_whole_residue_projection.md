> **RETRACTED IN PART 2026-12-14.** (1) The omega / CA-CA / bond-angle rows are circular -- the
> plane template that mode `resid` runs sets all of them; only the clash rate is independent.
> (2) Criterion (3), specificity >= 2.0 recorded as PASS at 2.90, is passed BETTER by the unguided
> arm (3.26) and falls monotonically with guidance strength, so it cannot fire.
> See RETRACTION_geometry_and_specificity_evidence.md.

# Whole modified-residue projection (bonds + angles, torsions free) at w = 0, 2, 4
Job 3677869, 5 records, 50 samples, one seed (20261208). Arms bp_r0 / bp_r2 / bp_r4.

**Verdict: w=2 passes four of the five criteria written before the run -- accuracy, gain,
specificity and clashes. It FAILS the torsion criterion: chi1 occupies the staggered rotamer wells
in 40% of samples against 54% unguided. w=4 fails three of five and is not an operating point.
The projection alone (w=0) is harmless and mildly beneficial.**

## The criteria, as pre-registered in the script header
| criterion (independent of what the bands set) | bp_r2 | bp_r4 |
|---|---|---|
| (1) per-state pepCA RMSD within +0.30 A of unguided, every B record | **PASS** (worst +0.185) | **FAIL** (7dyn +0.517, 7s8a +0.302) |
| (2) ungated projection >= 0.285 / >= 0.261 A | **PASS** (0.337 / 0.378) | **PASS** (0.324 / 0.616) |
| (3) specificity |dpred| responsive/control >= 2.0 | **PASS** (2.90) | **PASS** (2.50) |
| (4) chi1 spread >= 0.8x unguided AND staggered share not below unguided | spread **PASS** (1.19x) / staggered **FAIL** (40% vs 54%) | spread PASS (0.98x) / staggered **FAIL** (44%) |
| (5) clash rate within +5 points of unguided | **PASS** (75% vs 77%) | **FAIL** (88%, +11) |
| r0 reproduces unguided gain within 0.05 A | **PASS** (0.126 vs 0.131; 0.167 vs 0.200) | -- |

## Recovery, direction and accuracy (ungated is primary; gating is asymmetric, see errata)
| arm | 7ciq/7cir proj (% of crystal) | dir. | 7ciq/7dyn proj (%) | dir. | ratio | 7cir RMSD | 7dyn RMSD | 4nnx RMSD |
|---|---|---|---|---|---|---|---|---|
| unguided w=0 | 0.131 (7.1%) | 37/50 | 0.200 (8.6%) | 39/50 | 3.26 | 2.309 | 0.981 | 0.710 |
| **bp_r0** (w=0 + projection) | 0.126 (6.8%) | 37/50 | 0.167 (7.2%) | 37/50 | 3.15 | 2.319 | 1.008 | 0.726 |
| w=2 unprojected | 0.438 (23.8%) | 40/50 | 0.321 (13.9%) | 37/50 | 2.90 | 2.025 | 1.097 | 0.718 |
| w=2 + plane only | 0.396 (21.5%) | 39/50 | 0.410 (17.7%) | 39/50 | 2.96 | 2.049 | 1.064 | 0.691 |
| **bp_r2** (w=2 + residue) | 0.337 (18.3%) | 39/50 | 0.378 (16.3%) | 38/50 | 2.90 | **2.099** | 1.064 | 0.709 |
| w=4 unprojected | 0.273 (14.8%) | 37/50 | 0.542 (23.4%) | 42/50 | 2.34 | 2.152 | 1.344 | 0.818 |
| **bp_r4** (w=4 + residue) | 0.324 (17.6%) | 38/50 | 0.616 (26.6%) | 42/50 | 2.50 | 2.147 | 1.498 | 0.805 |
Controls under bp_r2: 7s7e/7s7f -0.109, 7s8f/7s8a -0.084 (unguided -0.017 / -0.023). They still move.
Each added constraint costs a little gain on 7ciq/7cir (0.438 -> 0.396 -> 0.337) and buys it back on
7ciq/7dyn (0.321 -> 0.410 -> 0.378). 7cir's own RMSD to crystal IMPROVES by 0.21 A at w=2.

## Chemistry: what is fixed, and what the bands cannot prove
Band-based checks pass BY CONSTRUCTION in a projected arm and are reported, not relied on:
touching-bond C-N violations 0.0% in every resid arm (unguided 36.5%, w=2 unprojected 68.8%).
Residue-wide check (share of samples with any bond out of band at the modified residue):

| arm | fail any | the failures |
|---|---|---|
| unguided w=0 | 49% | N-CA 26%, CA-CB 22%, CA-C 11% |
| w=2 unprojected | 95% | N-CA 75%, CA-CB 59%, CA-C 59% |
| w=2 + plane only | 65% | CA-CB 58% |
| **bp_r0** | **8%** | N-CA 7% |
| **bp_r2** | **29%** | N-CA 25% |
| **bp_r4** | **21%** | N-CA 19% |
CA-CB, CB-OG and the phosphoester are now clean; only N-CA remains, and it is a THRESHOLD effect,
not a breakage: measured N-CA at the modified residue is median 1.36-1.48 A with the failures at
1.24-1.30 and a few at 1.65-1.68, against an ideal 1.458 -- deviations up to 0.22 A, where the
starting point was 0.5-30 A. The rigid plane owns that bond and leaves a unit alone when its fit
RMSD is under 0.08 A, which permits roughly 0.2 A on a single bond. Tightening that tolerance would
start rewriting crystal-like geometry (crystal unit fit RMSD: median 0.040, p90 0.072).
Backbone geometry: omega < 150 deg in 0% and CA-CA out of range in 0-1% of samples in every resid
arm (unguided 2% / 34%; w=2 unprojected 56% / 88%).

## The independent failure: torsions
chi1 at the modified residue, circular spread and staggered-well occupancy (crystals: 67%, n=3):
| arm | chi1 spread | staggered | chi2 spread |
|---|---|---|---|
| unguided w=0 | 99.8 | 54% | 41.3 |
| bp_r0 | 99.0 | **59%** | 34.7 |
| w=2 unprojected | 156.1 | 52% | 57.1 |
| bp_r2 | 118.5 | **40%** | 44.6 |
| bp_r4 | 98.3 | 44% | 64.4 |
The projection is NOT freezing rotamers -- the spread is wider at w=2, not narrower, and w=0 + the
projection improves occupancy to 59%. What guidance does is push chi1 OFF the wells, and nothing in
a bond/angle projection can pull it back, because torsions are deliberately free. So the w=2
structures are correct in every bond and angle and still carry a strained side-chain rotamer.

## How violent the correction is (new diagnostic)
Maximum single-step displacement the projection applies, over all steps and samples:
w=0 mean 1.8 A (max 2.1), w=2 mean 7.3 (9.2), w=4 mean 17.7 (20.6). The correction scales with the
guidance strength, so a gain at w=4 is a large displacement partially repaired, not clean
chemistry. A per-sigma and per-atom-type breakdown is the next measurement.

## Limits
5 records, one seed, 3 responsive pairs of which the two post-cutoff ones are the SAME peptide
family. Recovered fractions are 16-18% of the crystal displacement. Ungated numbers are primary.
The residue bands and the intact gate are my own thresholds, validated on 5 crystals.
The job exited rc=1 from a bug in my own guard (`grep -c` with no match plus `|| echo 0` made a
two-line count); the data is unaffected and the guard is fixed in all four pilot scripts.
