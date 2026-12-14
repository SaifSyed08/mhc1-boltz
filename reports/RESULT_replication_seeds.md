> **RETRACTED IN PART 2026-12-14.** The omega and CA-CA rows at every seed are circular (the plane
> template sets them) and the specificity rows are passed better by the unguided arm. The seed
> replication of the GAIN stands. Separately, the full displacement-vector error shows 7ciq/7cir is
> worse than predicting no motion at every seed (RESULT_displacement_vector_error.md).
> See RETRACTION_geometry_and_specificity_evidence.md.

# Replication across keyed-noise seeds: one post-cutoff pair holds, the other does not
Job 3678154. w=2, whole-residue projection, 5 records, 50 samples, seeds 20261215 and 20261216,
each with its own partner arm and its own w=0 reference. Original seed 20261208 from job 3677869.

**Verdict: 7ciq/7dyn replicates at all three seeds and gets STRONGER at the new ones. 7ciq/7cir
does NOT -- at seed 20261216 it falls to 0.155 A, below the pre-registered 0.285 bar, with
directional agreement 28/50 (sign test p = 0.24, i.e. chance). Chemistry, geometry, accuracy and
specificity replicate cleanly at every seed; the torsion failure also replicates at every seed.
The single-seed result overstated how reproducible the recovery is.**

## The gain, each seed on its own (ungated mean projection, A; never pooled)
| pair | bar | seed 20261208 | seed 20261215 | seed 20261216 |
|---|---|---|---|---|
| 7ciq/7cir | 0.285 | **0.337** (39/50, p<0.001) | **0.302** (35/50, p=0.003) | **0.155** (28/50, p=0.24) FAIL |
| 7ciq/7dyn | 0.261 | **0.378** (38/50) | **0.560** (47/50) | **0.448** (42/50) |
| its own w=0, 7cir | -- | 0.126 | 0.100 | 0.052 |
| its own w=0, 7dyn | -- | 0.167 | 0.232 | 0.165 |
| gain over own w=0, 7cir | -- | 0.211 | 0.202 | **0.103** |
| gain over own w=0, 7dyn | -- | 0.211 | 0.328 | 0.283 |
| 4nny/4nnx (training) | -- | 1.219 | 1.336 | 1.334 |
Recovered fraction of the crystal displacement at w=2: 7ciq/7cir 18.3% / 16.4% / 8.4%;
7ciq/7dyn 16.3% / 24.2% / 19.4%. The unguided baseline is itself seed-dependent (7cir 0.052-0.131),
so quoting a recovery without its own-seed baseline beside it is meaningless.

**7ciq/7cir and 7ciq/7dyn share a peptide family AND the same unmodified partner (7ciq); only the
phosphorylated member differs.** So the failure is not about the family or the partner -- the same
guidance, on the same partner, recovers 7dyn's displacement reproducibly and 7cir's only sometimes.

## Everything else replicates (w=2, each against its own seed's w=0)
| quantity | seed 20261208 | seed 20261215 | seed 20261216 | criterion |
|---|---|---|---|---|
| specificity (ungated) | 2.90 | 2.95 | 2.88 | >= 2.0 PASS |
| intact samples | 248/250 | 246/250 | 240/250 | -- |
| residue-bond failures | 29% | 26% | 29% | by construction |
| omega < 150 deg | 0% | 0% | 0% | PASS |
| CA-CA out of range | 1% | 0% | 1% | PASS |
| clashes (w=2 vs own w=0) | 75 vs 77 | 73 vs 75 | 75 vs 69 | +5 PASS / PASS / **+6 marginal** |
| worst pepCA RMSD increase | +0.185 | +0.182 | +0.194 | <= +0.30 PASS |
| chi1 staggered (w=2 vs own w=0) | 40 vs 59 | 46 vs 69 | 52 vs 58 | **FAIL at all three** |
| chi1 spread (w=2 / own w=0) | 1.20x | 1.35x | 1.09x | >= 0.8x PASS |
The intact counts correct a number I mis-attributed earlier: 161/166/167 of 250 belonged to the
PLANE arms (bp_p0pl/p2pl/p4pl), not the residue arms. The residue arms are 248/250 at the original
seed, and the few remaining violations are O-P at 1.75-1.79 A against a 1.75 band edge -- the gate
labels those DETACHED, which overstates a 0.03 A excess.
The control record 7s8a's own accuracy worsens by about 0.19 A at every seed; that is the largest
accuracy cost and it lands on a control, not on a responsive record.

## What this does and does not say
* The MECHANISM reproduces: guidance plus whole-residue projection reliably produces a
  specific, chemically valid, accuracy-preserving displacement -- 4nny/4nnx (training) at
  1.22-1.34 A and 7ciq/7dyn at 0.378-0.560 A, every seed, every criterion but torsions.
* The CLAIM "recovers post-cutoff phospho-dependent conformation" cannot rest on 7ciq/7cir. One of
  the two post-cutoff pairs is seed-fragile, and at the seed where it fails its direction is
  indistinguishable from chance.
* Nothing here is tuned to these seeds; the taper was pre-registered before this ran
  (PLAN_sigma_taper.md) and these numbers do not change its design.

## Next, in order
1. More seeds on 7ciq/7cir specifically, to find out whether 0.155 is the outlier or 0.337 was.
   Three points cannot tell those apart.
2. The second peptide family (3fqt/3fqu, scripts/ls6_family_arm.slurm, prepared and unrun).
3. Only then the pre-registered taper.
