# Bond-length validity as a third filter, and whether the clash-clearance labeling signal generalizes to P4

2026-12-22. Answers three things Saif asked directly: (1) confirm "mean rmsd" in the
combined cluster+clash result means the simple mean over the whole kept cluster, not
top-1; (2) would adding bond-length validity as a filter inside the already-kept cluster
help further; (3) does the clash-clearance labeling signal (not just the qualitative
clash geometry) generalize from P6 to P4, tested on every record/family that actually has
a large enough real sample pool to support the test.

Scripts: `scripts/analysis/cluster_clash_bondcheck.py` (single-arm version, 7dyn/P6 only),
`scripts/analysis/cluster_clash_generalized.py` (the real answer -- runs the full
cluster+clash+bondcheck pipeline across every arm below in one script).

## (1) Mean rmsd confirmed

`rmsd_chosen = rmsd[labels == chosen].mean()` -- yes, the simple mean over every sample in
the kept cluster, not the top-1 sample. Re-printed directly in this run's output as a
double-check: kept cluster n=106, mean 0.751 -- matches the original result exactly.

## What pools actually exist (checked before running anything)

Surveyed every `val_peptide_rank*.jsonl` on LS6 before assuming "3 pairs" was available.
Only two pools are large enough for k-means to mean anything:
- **7cir, 7dyn**: 200 samples each (4 basin blocks x 50), same pool as the original result.
- **4nnx, 4nny**: 50 samples (1 block), arm `..._keyed_3fqB`.
No 7ciq/7cis pool exists above n=3 anywhere in the project (every other hit is a
training-run validation log, 3 samples per epoch -- unusable for clustering).

Then checked, directly from `build_metadata` + `peptide_map` (not assumed from memory),
which records actually carry a real phosphate for the clash signal to measure clearance
around: **7ciq has 0 SEP residues** (the unmodified ladder endpoint) and **4nny has 0 SEP
residues** (the unmodified reference) -- neither supports this test at all, there is no
phosphate to measure clearance from. **7cir has SEP at peptide position 3 (P4) only** --
P6 is plain SER in its own crystal, so the original script's P6-only convention was never
testable on 7cir. **7dyn has SEP at BOTH position 3 (P4) and position 5 (P6)** -- doubly
phosphorylated, so it supports a test at either position. **4nnx has SEP at position 3
(P4)**. This gives exactly **3 real, meaningful P4 tests across 2 families** (7cir, 7dyn,
4nnx) plus the **1 existing P6 test** (7dyn) -- not a guessed "3 pairs," but what the
data actually supports.

## (3) Does the clash-clearance signal generalize to P4? No -- and not just "no," backwards.

| family | position | record | n | full mean | kept mean | rejected mean | p (two-sided) | kept is the BETTER cluster? |
|---|---|---|---:|---:|---:|---:|---:|---|
| RRFSRSPIRR | P6 | 7dyn | 200 | 0.959 | **0.751** | 1.194 | 2.69e-16 | **yes** (original result) |
| RRFSRSPIRR | P4 | 7dyn | 200 | 0.959 | 1.194 | **0.751** | 2.69e-16 | **no -- backwards** |
| RRFSRSPIRR | P4 | 7cir | 200 | 2.344 | 2.321 | 2.380 | 0.43 | no effect (null) |
| RQASLSISV | P4 | 4nnx | 50 | 0.650 | 0.705 | **0.607** | 0.018 | **no -- backwards** |

The P6 result is the only one where "kept" is actually the lower-rmsd cluster. At P4, on
the exact same 7dyn samples, the clash-clearance signal picks the literal same two clusters
(same k-means partition -- clustering only depends on P4-P7 burial shape, not on which
position labels it) but flags the WRONG one as better: same U-statistic magnitude, same
p=2.69e-16, means swapped. On 4nnx it's weaker but the same direction: significant, and
backwards. On 7cir it's just null.

**This is not noise, and it is consistent with what was already found qualitatively**
(`RESULT_mechanism_generalization_p4_vs_p6.md`): P6's real crystal structure shows a clean,
complete backbone relief (zero clashing contacts) when phosphorylated, while P4's real
structure stays in a persistently tight pocket (2 contacts under 3.0 A) even in truth. If
the true P4 conformation is inherently tight, then a PREDICTED sample with unusually HIGH
P4 clearance isn't converging toward the truth -- it's drifting away from the true tight
packing into an artificially relaxed, wrong conformation. That would explain exactly this
pattern: high P4 clearance tracking WORSE rmsd, on both records that have a real P4
phosphate. **The clean takeaway for the combined cluster+clash method: the clash-clearance
labeling step is P6-specific, same as the underlying mechanism it's built on. Do not apply
it at P4 without inverting the sign, and even then, there's no evidence it would help --
the honest statement is "this labeling step doesn't transfer," not "transfers with a sign
flip."**

## (2) Does bond-length validity help as a third filter? No, in any of the 4 cases.

Bond-valid = passes the project's standard gate (`check_chem_validity.py` bands:
backbone C(i)-N(i+1) 1.20-1.45 A, OG-P phosphoester 1.35-1.75 A), computed directly on the
same in-memory predicted coordinates already loaded for clustering -- no re-reading PDBs.

| arm | bond-valid share (full pool) | valid mean rmsd (within kept cluster) | invalid mean rmsd (within kept cluster) | p |
|---|---:|---:|---:|---:|
| 7cir / P4 | 25.5% | 2.244 (n=30) | 2.346 (n=91) | 1.0 |
| 7dyn / P6 | 5.5% | 0.851 (n=3) | 0.748 (n=103) | 0.94 |
| 7dyn / P4 | 8.5% | 1.319 (n=8) | 1.182 (n=86) | 0.21 |
| 4nnx / P4 | 42.0% | 0.641 (n=9) | 0.748 (n=13) | 0.14 |

No case reaches significance, and the direction isn't even consistent (valid is better in
2 of 4, worse in 2 of 4). Two separate reasons this doesn't work as a filter, both visible
in the table: first, there usually aren't enough valid samples left to filter with --
bond-valid share is only 2.8-8.5% inside the kept cluster for both phosphorylated 7dyn
tests, consistent with the project's already-established finding that most phospho samples
have a broken backbone at all (`run-hygiene-rules` memory, "every phospho arm in this
project has a broken peptide backbone"). Second, even where there's enough to test (4nnx,
42% valid), it still isn't significant. **Answer to the original question: we don't use it
because it was never tried until now, and now that it has been, it doesn't help** --
whatever bond validity is picking up on, it isn't the same thing the clash-clearance signal
already picks up on, and it doesn't add anything on top of it.

## Addendum: yes, we already have an oracle-free detector for which position to trust -- we just hadn't connected it explicitly

Saif asked directly: why not just automatically detect the correct position, oracle-free,
rather than already knowing from this table which one works? Answer: the pieces already
existed (the real-structure clash/relief measurement from
`RESULT_mechanism_generalization_p4_vs_p6.md`, extended here with two more measurements
on the same, already-available reference structures -- no new compute), and connecting
them gives a clean, monotonic rule that is oracle-free **with respect to the ensemble**:
it needs zero Boltz samples and zero rmsd-to-truth, only a ONE-TIME measurement of the
phosphosite's own real/reference structure, done before generating anything.

| position / record | real-structure clearance | contacts <3.0 A | ensemble labeling result |
|---|---:|---:|---|
| 7DYN P6 | 5.294 A | 0 | **works** (0.751 vs 1.194, p=2.7e-16, correct direction) |
| 7CIR P4 | 3.321 A | 0 | **null** (2.321 vs 2.380, p=0.43) |
| 7DYN P4 | 2.698 A | 3 | **backwards** (1.194 vs 0.751, p=2.7e-16, wrong direction) |
| 4NNX P4 | 2.536 A | 2 | **backwards** (0.705 vs 0.607, p=0.018, wrong direction) |

Perfectly monotonic across all 4 points: the larger the real structure's own clash
clearance at that phosphosite, the more the ensemble-level clash-clearance signal is worth
trusting as a cluster label, down to actively backfiring once real clearance drops under
~3 A. This is the exact same principle `RESULT_burial_shape_fingerprint.md` already
established for a different decision (truth-burial-divergence predicting whether a FAMILY
is worth testing at all) -- applied here to a different decision (which PHOSPHOSITE's
clash margin to trust), using a measurement this project had already made for an unrelated
reason (checking whether the clean-relief mechanism generalizes).

**Caveat, stated plainly:** n=4. A perfectly monotonic order at this sample size is
consistent with a real, mechanistic effect (it was predicted qualitatively by the clash
mechanism BEFORE this quantitative check confirmed it, not fit to it after the fact) but
is not proof against coincidence. The honest rule to state to Ernest is "pre-screen by
real-structure clearance before trusting a position's clash signal, with 4 points of
support and a mechanistic reason to expect it," not "proven."

**Real-deployment caveat:** all 4 points here use the deposited crystal of the modified
state itself, which won't exist for a genuinely novel peptide. The natural next test is
whether a MODEL'S OWN prediction of the unmodified backbone can substitute for the real
structure in this same pre-screen -- untested, flagged as the next step, not run here.

## Bugs caught while generalizing (both before any number was trusted)

1. Hardcoded 10-residue-peptide assumptions (`range(10)`, `range(9)` for backbone bonds) --
   crashed on 4nnx's 9-mer (RQASLSISV). Fixed to use the actual peptide length.
2. **Repeated the exact source-vs-dump-indexed `resolved` mask bug already found and fixed
   once this session in `mechanism_clash_v2.py`** (`resolved_dump[dump_i] = ra.resolved[src_i]`
   instead of `ra.resolved[dump_i]`) -- copied the old pattern into this new script's own
   `load_pred_meta` without re-applying the fix, and it crashed on 4nnx for the identical
   reason (non-identity remap, 3145 source atoms vs 3135 dump atoms). Caught immediately by
   the crash, not silently. Worth a standing note: a bug fixed in one script this session
   doesn't fix it in a new script that copies the same pattern -- the underlying helper
   function should probably be shared, not re-pasted, going forward.
