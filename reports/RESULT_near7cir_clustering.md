# RETRACTED 2026-12-21: this finding does not survive adversarial review

**The "genuine mode" claim below is wrong and must not be cited as a positive result.**
Saif asked for a six-point attack on it before presenting; full attack script:
`scripts/analysis/attack_cluster.py`. The decisive failure is check 1 -- the exact
objection Saif raised as "the main objection":

**Check 1 (distance-matched null): FAILS, decisively.** The original null (1000 random
size-9 subsets of all 200) is confounded -- any group selected for proximity to a FIXED
point is mechanically tighter than a random subset, by the triangle inequality, regardless
of whether anything real is going on. The corrected null uses every one of the 200 samples
in turn as an alternative center and takes ITS nearest 9 neighbors, which carries the same
"selected for proximity" structure without being specific to 7CIR. Under this null, the
near-7CIR group's 0.757 A observed mean sits at the **77th percentile** (null median 0.549
A) -- less tight than a typical nearest-neighbor set, not more. The 0.2nd-percentile result
originally reported came entirely from the confound, not from anything special about 7CIR.

**Check 3, done properly, adds an independent reason to distrust the group**: all 9 of 9
near-7CIR samples carry SOME non-bonded clash under 2.0 A with the heavy chain (only 1 of 9
carries the specific SEP4-Arg5 clash previously flagged). Every member of this "cluster" is
sterically broken somewhere.

Checks 2, 5, 6 nominally survive but don't rescue the finding given check 1's failure (full
detail below the original report, which is kept for the record, not as a live claim).

**Corrected statement:** the near-7CIR tail is not demonstrated to be a real mode. It is not
obviously distinguishable from the ensemble's generic nearest-neighbor structure, and every
member of it has some chemical defect. "9/200 form a real cluster" is retracted.

---

# [RETRACTED, kept for record] The tight near-7CIR tail is a genuine mode; the broader B1 rate is not

2026-12-21. Executes `PREREG_near7cir_clustering.md` exactly, against the 200
keyed-noise samples already on disk (jobs 3684866-3684869). CPU only. Script:
`scripts/analysis/cluster_near7cir.py`.

## Sanity checks, before anything else

Every published count reproduced exactly from an independent re-extraction of
the per-sample data (not a reuse of the stored numbers):

```
AA < 1.50:  9  (report says 9)
B1 (AA<AB): 31 (report says 31)
intact:     51 (report says 51)
best AA:    0.8235 (report says 0.824)
```

The per-sample recomputation of `AA` via this script's own frame extraction
matches `cross_error_matrix.matrix`'s own `AA` to float tolerance (asserted in
code, not eyeballed) — two independent paths through the same frame agree.

## The clustering test

Test statistic: mean of the within-group pairwise peptide-Cα RMSD (10
residues, the modified one included), all samples already co-registered into
the one common frame `score_state_contrast.py` uses (A's own truth groove).
Null: 1000 random size-matched subsets of the full 200.

| group | k | observed mean pairwise RMSD | null median | percentile | verdict |
|---|---:|---:|---:|---:|---|
| **G_near9** (AA < 1.50) | 9 | **0.757 Å** | 1.379 Å | **0.2** | **GENUINE MODE** |
| G_b1 (31, AA<AB) | 31 | 1.349 Å | 1.386 Å | 36.6 | AMBIGUOUS |
| G_intact (51, B0 pass) | 51 | 1.277 Å | 1.375 Å | 7.6 | AMBIGUOUS (close) |
| G_broken (149, B0 fail) | 149 | 1.404 Å | 1.373 Å | 89.1 | **SCATTER** |

Ensemble-wide mean pairwise RMSD over all 19,900 pairs: 1.373 Å — the null's
own center, as it should be.

## Reading this against the pre-registered rule

**The strict near-miss group is a genuine cluster, not scatter.** The 9
samples under 1.50 Å sit at the 0.2nd percentile of the null — the kind of
margin that does not need a looser bar to be convincing. This is the strongest
available evidence that 7CIR's basin is a real, compact region the sampler
visits, not nine independent draws that each happened to land closer to 7CIR
than 7DYN from different directions.

**The broader B1 set does not inherit this.** 31/200 satisfy `rmsd(A) <
rmsd(B)` — the primary criterion the basin report headlines — but as a group
those 31 sit at the 36.6th percentile of the null: unremarkable clustering,
indistinguishable from a random same-size subset. **Most of the 31 are not
part of one coherent alternate pose.** They are scattered samples that happen
to be nominally nearer A than B, without being near each other. The honest
statement is: *9 of 200 samples form a real cluster near 7CIR; the other 22
B1-qualifying samples do not obviously belong to it.*

This sharpens, rather than contradicts, `RESULT_the_basin_is_reachable...`:
the basin **is** reachable — the 9-sample cluster is the direct evidence — but
the 31/200 = 15.5% figure should not be read as "15.5% of draws reach the
basin." A cleaner future statistic is the near-threshold rate (9/200 = 4.5%),
which is what actually clusters.

**Chemical validity is a weaker, directionally-interesting signal, not a
finding.** G_intact sits at the 7.6th percentile — just outside the
pre-registered 5th-percentile bar for "genuine" — so this is reported as
ambiguous, not rounded up to a discovery. G_broken sits at the 89.1st
percentile: broken samples are, if anything, *more* spread out than a random
subset, consistent with covalent failure being a diffuse, non-specific defect
rather than a second mode.

## The 0.824 Å sample's contact geometry, independently verified

Block `keyed_basin_20261218`, sample index 1. Checked directly from the
coordinate dump, not taken on report:

**Confirmed: a 1.992 Å SEP4(O1P)–Arg5(NH2) contact**, matching the figure
exactly. This is the *intra-peptide* salt bridge named in
`RESULT_the_basin_is_reachable...`'s "what this licenses next" section
(SEP4–Arg5), not a contact with the heavy chain's Arg62. In 7CIR's own
crystal the same pair is 6.199 Å apart — not engaged at all; the crystal's
real SEP4–Arg5 contact is O3P–NE at 3.321 Å, a plausible salt-bridge distance,
not a clash.

**A second, separate defect**, independently located while checking the
first: a 1.294 Å contact between a peptide arginine (CZ/NH1/NH2) and
heavy-chain Glu's OE1 — this is the previously-reported non-bonded clash from
the report's amendment, confirmed to be a *different* atom pair, inter-chain,
not the SEP4–Arg5 one.

**So the single best sample achieves its 0.824 Å backbone accuracy alongside
two separate non-physical contacts, not one, and one of them is a fabricated
salt bridge at the exact phosphorylation site that does not exist in the
crystal.** Whatever is pulling the backbone into the right place may be doing
so partly through this spurious contact rather than a correct side-chain
pose. Per the pre-registration, this sample's contact geometry must accompany
any future citation of it.

## Reproduce

```
python3 scripts/analysis/cluster_near7cir.py --a 7cir --b 7dyn \
  --arms capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261217,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261218,\
capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261219

python3 scripts/analysis/check_best_sample_contacts.py
```
