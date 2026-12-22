# The still-open labeling problem from the burial-shape clustering is answered by the clash mechanism — oracle-free, end to end

2026-12-22. Direct follow-up to two separate results from this project:

- `RESULT_burial_shape_fingerprint.md`, Design 2: unsupervised k=2 clustering on each
  sample's P4-P7 burial shape recovers which conditioning arm a sample came from
  (74.5-87% accuracy on 7CIR/7DYN and 4NNY/4NNX) with **no crystal reference used to form
  the clusters**. But that report's own closing line says the real problem is still open:
  *"how to pick which cluster is 'the right one' at genuine deployment time with no
  reference available at all."*
- `RESULT_p6_clash_mechanism.md`: phosphorylated P6 physically cannot coexist with an
  unmoved backbone (independently audited, rotamer-sweep-confirmed). `groove_clearance_selection.py`
  turned this into a per-sample oracle-free signal (does *this sample's own* predicted SEP6
  clash with the rest of *that same sample's* own predicted structure) — but tested alone,
  ranking all 50 of 7DYN's samples by it, it did **not** correlate with rmsd (rho=-0.0985,
  p=0.496, reported honestly as a null result the same day).

This result combines them: use the clustering to split the ensemble into two
conformational populations with no reference, then use the clash signal — not to rank
samples, but to pick **which cluster to keep** — also with no reference. Neither step ever
touches crystal truth.


**Correction, 2026-12-22, post-audit:** every p-value in this report was originally quoted one-sided (half the correct value), because the scripts were first run via LS6's bare `python3` (system scipy 1.6.1, whose `mannwhitneyu` silently defaults to a one-sided test with no warning visible in piped output) rather than the project's `.venv-ls6` (scipy 1.18.1, two-sided default). The scripts now pass `alternative="two-sided"` explicitly so this can't recur regardless of which python picks them up. No qualitative conclusion changes -- every significant result stays significant two-sided, the one null result stays null -- but every number below is corrected from what first shipped. Caught by an independent audit, not by me.

## Method

Pool: 7DYN-conditioned samples, 4 independent basin blocks
(`capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_{20261216,17,18,19}`), n=200 (4x50).
Same pool `p6_depth_proxy.py` and the shape-fingerprint work used.

1. **Cluster (oracle-free).** For each sample, CA depth at P4/P5/P6/P7 (signed distance
   from the plane fit to the fixed groove Cα cloud, Kabsch-aligned per sample — the same
   depth proxy `RESULT_p6_burial_basin200.md` Follow-up 3 showed beats SASA burial). Z-score
   the 4-D vector, manual k-means k=2 (no sklearn on this node; 20 restarts, lowest
   inertia). 94/106 split.
2. **Label (oracle-free).** For each sample, groove clearance: min distance from its own
   predicted SEP6 heavy atoms (P, O1P, O2P, O3P) to the rest of that same sample's own
   predicted structure (same computation as `groove_clearance_selection.py`). Take the
   cluster with the **higher mean clearance** — less self-clash — as the one to keep.
   Mean clearance: cluster0 4.067 Å, cluster1 4.507 Å → keep cluster1 (n=106).
3. **Score.** pep_rmsd read directly from each block's own `val_peptide_rank*.jsonl` (not
   recomputed — an earlier draft of this script recomputed it with a frame mismatch and got
   a nonsense ~29.5 Å; caught immediately by the sanity-check magnitude, fixed by reading
   the project's own precomputed value instead of re-deriving the alignment).

## Result

| | n | mean rmsd | median rmsd |
|---|---:|---:|---:|
| Full pool | 200 | 0.959 | 0.912 |
| **Kept cluster (clash-picked)** | 106 | **0.751** | **0.674** |
| Discarded cluster | 94 | 1.194 | 1.198 |

Mann-Whitney kept vs. discarded (two-sided): U=1637, **p=2.69e-16**.

**Holds in every one of the 4 independent blocks taken separately** (not just pooled):

| block | kept-cluster mean rmsd | discarded-cluster mean rmsd |
|---|---:|---:|
| 20261216 | 0.762 | 1.326 |
| 20261217 | 0.644 | 1.148 |
| 20261218 | 0.706 | 1.163 |
| 20261219 | 0.851 | 1.197 |

The kept cluster beats the discarded cluster in all 4 blocks, by 0.35-0.56 Å each time.
This is not pooling noise or one lucky block.

**Check for circularity, both directions:** the clustering step uses only CA depth
(structure, no rmsd, no truth beyond the one fixed reference frame shared by every sample
and block). The labeling step uses only clash geometry within a single sample's own
coordinates (no truth, no rmsd). rmsd enters nowhere until the final scoring line. Neither
step could have "seen" the answer.

**What this is not:** the per-sample clash signal *alone*, ranking all 200 by clearance,
still does not pick a good top-1 (best-by-clearance sample ranks 101/200 by rmsd — same
ceiling-effect null as the earlier same-day test). The signal only becomes useful as a
**between-cluster** discriminator on top of the shape clustering, not as a per-sample
ranker. That is a real, specific claim, not "clash correlates with rmsd" restated.

## Scope, honestly

- **One family (7DYN) tested.** The shape-clustering half is already shown to generalize to
  a second family (4NNY/4NNX, `RESULT_burial_shape_fingerprint.md`), but the clash-labeling
  half is specific to a phosphorylated P6 clashing with the groove floor — it has no
  equivalent yet on a family whose modified position isn't P6. Extending this needs a
  family-appropriate clash geometry worked out fresh, not a reuse of this one.
  **Say "one family" until that's done, not "generalizes."**
- The ~22% mean-rmsd reduction (0.959 → 0.751 Å) is a real number for this exact pool, not
  a general claim about the model's ceiling — 7DYN's own ensemble was already mostly
  clash-free in absolute terms (median clearance 4.4-4.6 Å across all 4 blocks, well clear
  of the ~3.0 Å clash band used earlier); this result works on the **graded, continuous**
  margin between the two cluster means, not on a hard clash/no-clash split.
- k-means here used 4 features and 20 restarts; not re-run with a different clustering
  algorithm or k as a robustness check beyond the per-block consistency table above.

## Addendum 2026-12-22: which positions, whether clustering earns its keep, and which burial metric — all checked

Four follow-up questions, same 7DYN 200-sample pool, same clash/clearance signal held fixed
so only one thing changes at a time.

**1. Is more positions better (P3-P7, or all 10)?** No — P4-P7 (4 positions) is the best of
the three tried, and adding positions makes it worse, not better:

| positions | kept mean rmsd | rejected mean rmsd | p (Mann-Whitney) |
|---|---:|---:|---:|
| **P4-P7 (4 positions)** | **0.751** | **1.194** | **2.69e-16** |
| P3-P7 (5 positions) | 0.816 | 1.074 | 3.72e-6 |
| all 10 positions | 0.853 | 1.046 | 8.5e-4 |

Every extra position is a dimension k-means can get distracted by that doesn't carry the
P6/P7-dominated signal (consistent with `RESULT_burial_shape_fingerprint.md`'s own finding
that centroid separation concentrates in P6/P7). More features is not automatically better
for an unsupervised split — this is a case where it measurably hurts.

**2. Do we even need the shape-fingerprint clustering, or does the clash signal alone do
this?** The clash signal alone is real, but far weaker than the combined method:

| method | high group mean rmsd | low group mean rmsd | p |
|---|---:|---:|---:|
| Clearance alone, median split (n=100/100) | 0.879 | 1.039 | 0.00587 |
| Clearance alone, matched group sizes (106/94) | 0.884 | 1.044 | 0.00365 |
| **Shape-cluster, then clash to pick (this result)** | **0.751** | **1.194** | **2.69e-16** |

The clustering step roughly **triples the gap** between groups (0.160 Å vs 0.443 Å) and
improves significance by about 13 orders of magnitude. This matches the earlier finding that
clash/clearance alone, as a per-sample *ranker*, is null (rho=-0.0985 on this same arm) — it
only becomes strongly useful once the shape clustering has already separated the ensemble
into two coherent conformational populations first. Neither piece alone does what the
combination does.

**3. How much does the burial metric itself matter — SASA vs. the CA-depth proxy?** A lot.
Redid the whole pipeline with true SASA burial (freesasa, Lee-Richards, probe 1.4 Å) at
P4-P7 instead of the plane-distance depth proxy, same clash-labeling step, same pool:

| burial metric | kept mean rmsd | rejected mean rmsd | p |
|---|---:|---:|---:|
| **CA-depth proxy (this result)** | **0.751** | **1.194** | **2.69e-16** |
| SASA burial | 0.928 | 0.984 | 0.387 (not significant) |

SASA-based clustering on the exact same positions and the exact same clash-labeling step
produces no usable separation at all. This is consistent with — and now gives a second,
independent confirmation of — the project's earlier finding (`RESULT_p6_burial_basin200.md`,
Follow-up 3) that the depth proxy outperforms SASA burial. **The choice of burial metric is
not interchangeable here; it's load-bearing.**

**4. Does the mechanism generalize to a second family?** Not yet tested, and it's not a
small follow-up. 4NNX/4NNY (the second family the shape-clustering *half* of this method
already generalizes to) is phosphorylated at **P4**, not P6 (`RESULT_phosphorylation_retokenises.md`).
The P6-specific clash mechanism (phosphorylated P6 vs. the groove floor) has no reason to
transfer to a different site without redoing the transplant/clash geometry at P4 specifically
— new work, not a parameter change. **Say "one family, one site" until that's actually done.**

