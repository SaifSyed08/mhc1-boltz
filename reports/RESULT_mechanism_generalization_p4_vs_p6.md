# Does the "phosphate needs room" mechanism generalize beyond P6? Partially — and the difference is itself informative

2026-12-22. Direct follow-up to `RESULT_p6_clash_mechanism.md`, generalizing the transplant/
clash method to a position parameter instead of hardcoding P6, and applying it to a second
family (4NNX/4NNY, phosphorylated at **P4**, per `RESULT_phosphorylation_retokenises.md`).

## A real mistake caught before it shipped

First attempt at generalizing used the **wrong donor convention** without realizing it: the
original P6 test borrows a real phosphoserine's internal geometry from **7CIR's own P4**
(same peptide, a different already-phosphorylated site) and grafts it onto P6's unmoved
frame. My first generalized script instead borrowed from **7DYN's own real P6** — a different
structure entirely — and got a different number (2.310 Å vs. the original's 1.725 Å) with no
error raised. Caught by re-running the exact committed `mechanism_clash_test.py` script fresh
and finding it still printed 1.725 Å, then bisecting the difference down to which donor
geometry was used (confirmed byte-identical transplant math and clash-counting logic between
old and new scripts; the only difference was which real phosphoserine's geometry was copied).
**Fixed by making the donor explicit and testing both conventions on purpose** rather than
picking one by accident.

A second, separate bug: `load_true()`'s resolved-mask indexing (`ra.resolved[src_i]`) silently
works for 7CIR/7DYN/7CIQ only because those records happen to have an identity `remap` (every
source atom maps straight to the same-numbered dump slot, verified directly: 0 positions where
`src_i != dump_i`). It is not actually correct in general — `score_phosbench.Rec.resolved` is
indexed by **dump** position everywhere else it's used in that file (confirmed by reading
`score_phosbench.py`'s own internal uses). It crashed outright on 4NNX, whose `remap` is not
an identity (3145 source atoms vs. 3135 dump atoms, consistent with the atom-tokenization
`RESULT_phosphorylation_retokenises.md` documents). Fixed by indexing `ra.resolved[dump_i]`
instead. **This does not change any already-published number** (7CIR/7DYN/7CIQ's identity
remap means both indexing conventions give the same answer there) but would have produced
silently wrong `resolved` flags on any future record whose remap isn't an identity, so it's
fixed at the source (`scripts/analysis/mechanism_clash_v2.py`) rather than left for the next
person to rediscover.

## Part 1: reproduction (RRFSRSPIRR, P6) — confirmed exactly

Same-peptide donor (7CIR's own real P4 → P6's unmoved frame), the original convention:

| target | donor | min dist | <2.5A | <3.0A | matches original report |
|---|---|---:|---:|---:|---|
| 7CIR hypothetical SEP6 | 7CIR's own P4 | **1.725 A** | 4 | 13 | yes, exact |
| 7CIQ hypothetical SEP6 | 7CIR's own P4 | **2.098 A** | 3 | 6 | yes, exact |

Bit-for-bit reproduction of `RESULT_p6_clash_mechanism.md`'s headline numbers from a from-scratch
rerun, on an independently-sourced arm for the control records (7CIR read from
`capeval_zeroshot_4nny-4nnx_s20261214` instead of `conf_real_20261216` — different arm, same
underlying crystal truth, confirmed identical beforehand).

**Cross-structure donor robustness check** (7DYN's own real P6 used as a generic phosphoserine
rotamer, grafted onto 7CIR/7CIQ instead): gives different specific numbers (2.310 A, 2.750 A)
but the **same qualitative conclusion** — both still land tighter than each record's own
unmodified-OG-alone control (2.786 A, 3.530 A respectively). The room problem is not an
artifact of which real phosphoserine conformation you happen to borrow.

## Part 2: generalization test (RQASLSISV, P4) — the mechanism's *direction* holds, its *magnitude* does not

4NNX is phosphorylated only at P4 (no second real phosphosite in the same peptide to borrow
from, unlike 7CIR), so only the cross-structure donor convention is possible here. Tested with
two different donors (7CIR's own P4, 7DYN's own P6) for a robustness check on the donor choice
itself:

| target | donor | min dist | <2.5A | <3.0A |
|---|---|---:|---:|---:|
| 4NNY hypothetical SEP4 (unmoved backbone, SER→SEP) | 7CIR's P4 | 2.867 A | 0 | 2 |
| 4NNY real unmodified OG alone, for scale | — | 3.283 A | 0 | 0 |
| **4NNX hypothetical transplant onto its own frame** | 7CIR's P4 | 2.038 A | 1 | 1 |
| **4NNX REAL own SEP4 (actual experimental structure)** | — | **2.536 A** | **0** | **2** |
| 4NNY hypothetical SEP4 | 7DYN's P6 | 3.713 A | 0 | 0 |
| 4NNX hypothetical transplant | 7DYN's P6 | 2.389 A | 1 | 1 |

**The key difference from P6:** at P6, the real experimental structure (7DYN) shows
essentially zero clash (5.294 A, 0 contacts even at <3.0 A) — a dramatic, complete relief. At
P4, **4NNX's own real structure still sits at 2.536 A with 2 contacts under 3.0 A** — tighter
than 4NNY's unmodified control (3.283 A), consistent with phosphorylation still costing
*something*, but nowhere near the full relief P6 gets. The real structure is roughly
0.1-0.5 A looser than the hypothetical-unmoved-backbone transplants (2.04-2.39 A), so there
is *some* accommodation, just a small fraction of what P6 shows.

**Honest reading:** the qualitative mechanism — a real phosphoserine conformation does not fit
for free, something has to give — shows up at both sites. But "phosphorylation forces a clean
backbone shift that removes the clash entirely" is a P6-specific finding, not a general law.
At P4, the real structure appears to tolerate a tighter contact than P6's pocket does, by
some combination of local flexibility this rigid CA-CB-OG method doesn't capture, a
genuinely different rotamer solution, or a resolution/refinement effect in the deposit itself
— not distinguished here. This is also consistent with other already-established project
facts: P4 is harder to sample correctly than P6 in this project's unrelated prior work
(`LIVE.md`: "P4 cannot be sampled; P6 can... chi1 is wrong ~70 degrees" for P4 specifically),
which this result did not set out to explain but does not contradict either.

**Say "the room problem generalizes; the clean-relief mechanism does not" — not "the
mechanism generalizes."**

## What this does not yet show

- Only one additional family tested (4NNX/4NNY). The P6 family has a second real phosphosite
  within the same peptide to use as a donor; most single-phosphosite families won't, so the
  cross-structure donor convention (demonstrated here as robust to donor choice) is the one
  that will need to generalize further, not the same-peptide convention.
- Why P4's real structure keeps a tighter contact than P6's is not explained here — flagged,
  not solved.
- This is still a static, rigid-geometry transplant test, not a sampling or scoring method.
  Whether it's useful as a selection signal at P4 (the way the P6 version became one, in
  `RESULT_oracle_free_cluster_plus_clash.md`) has not been tested.
