# PRE-REGISTRATION: three follow-ups on the P6 burial result

Written before computing each. 2026-12-21. Each section registered immediately before
that follow-up is run, and results are reported one at a time, not batched.

## Follow-up 1: retrieval table (the headline)

Rank all 200 7CIR-conditioned samples by P6 burial **descending** (higher burial predicted
better, per the confirmed sign of rho(burial, AA) = -0.313). Report, in the exact format of
`RESULT_the_selector_fails_and_why.md`'s C3 table:

```
top-1   best rmsd <x>   random best-of-1  <y>   gain <x-y with sign>
top-5   best rmsd <x>   random best-of-5  <y>   gain ...
top-10  best rmsd <x>   random best-of-10 <y>   gain ...
```

**Pooled, global ranking** (one ranking over all 200, not leave-one-block-out): "best rmsd"
in top-K = min(AA) among the K highest-burial samples. "random best-of-K" = E[min of K
random draws from the full 200], estimated by 1000 resamples without replacement, seed 0 —
same null style `cluster_near7cir.py` used tonight, and the same quantity (expected best-of-
K under random selection) the original report's C3 table reports, so the two are directly
comparable as instructed. "gain" = random - best (positive = burial beats random).

**Per-fold**: for each of the 4 seed blocks (50 samples each), rank that block's own 50 by
burial descending, take its top-1 AA, compare to that block's own random baseline = mean(AA)
over the block (matching `basin_selector.py`'s convention `rnd = float(e.mean())` exactly).
Report how many of 4 folds have top-1 beating its own block mean.

No decision threshold beyond the comparison itself — the original report's own bar was
simply "beats random," reported plainly whichever way it falls.

## Follow-up 2 (registered now, run only after follow-up 1 is reported)

Spearman(burial, Delta) on 7DYN's own 200-sample set (same 4 basin-run blocks, record=7dyn
instead of 7cir — P6 is SEP there, phosphorylated, so the shared-atom-set guard in
`pred_sasa.py` still applies but now scores a modified residue; position-6 identity and
atom-count will be printed and checked, not assumed equal to the 7cir case). Then on
3FQT/3FQU if a matching 200-sample (or any N-sample) basin-style dump exists on disk — check
first, do not launch anything to generate one. Decision rule, fixed now: if the sign of
rho(burial, Delta) flips (positive instead of negative) or |rho| falls under 0.3 on either
record, that record's result is "burial is not a cross-record selector," stated as plainly
as a confirmation would be.

## Follow-up 3 (registered now, run only after follow-up 2 is reported)

Trivial-baseline control: compute two crude depth proxies on the same 200 7CIR-conditioned
samples, already-available coordinates, no new SASA calculation: (a) P6 Cα depth = distance
from the groove floor, operationalized as distance from P6's Cα to the centroid of the
groove-floor Cα atoms (the shared groove positions `score_state_contrast.groove_map` already
defines) in the direction perpendicular to the groove's own mean plane -- concretely,
signed distance of P6-CA from the least-squares plane fit to the groove Cα cloud, so
"deeper into the groove" has a consistent sign; (b) mean peptide Cα depth, same plane,
averaged over all 10 peptide positions. Spearman each against Delta on the same 200 samples.
Decision rule, fixed now: if either crude proxy reaches |rho| within 0.05 of burial's -0.748,
burial adds nothing mechanistically beyond a depth readout, and that will be the stated
conclusion; if both proxies are clearly weaker, burial's SASA computation (which integrates
occlusion by the whole 3D environment, not just one axis) is doing real work beyond depth
alone, and that will be the stated conclusion instead.
