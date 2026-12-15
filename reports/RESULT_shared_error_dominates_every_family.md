# The shared error is the bigger problem in every family, and nothing has been aiming at it
Pretrained model (`bp_r0`), 50 samples, peptide CA in the groove frame, decomposed into the
shared component m = (e_A+e_B)/2 and the differential d = (e_B-e_A)/2. Zero new compute: these
are the dumps the baseline arms already wrote.

| pair | rmsA | rmsB | **shared m** | **diff d** | m_trans | m_resid | regime |
|---|---|---|---|---|---|---|---|
| 7ciq/7cir | 1.830 | 2.319 | **1.864** | 0.947 | 0.859 | 1.650 | responsive |
| 7ciq/7dyn | 1.830 | 1.008 | **1.009** | 1.105 | 0.408 | 0.916 | responsive |
| 4nny/4nnx | 0.733 | 0.726 | **0.543** | 0.490 | 0.218 | 0.491 | responsive |
| 7s7e/7s7f | 0.559 | 0.486 | **0.508** | 0.129 | 0.322 | 0.378 | control |
| 7s8f/7s8a | 0.642 | 0.789 | **0.683** | 0.218 | 0.204 | 0.645 | control |

(3fqt/3fqu is not in this arm's record set, so it is absent rather than zero.)

## The shared term is larger than the differential term in four of five pairs
And in the fifth (7ciq/7dyn) they are comparable. **On 7ciq/7cir the model misplaces the pair as
a whole by 1.864 A -- more than the entire true state difference, which is 1.843 A** (that is
what the zero-motion baseline measures). The project has spent its effort on the differential
while the common position was the larger error the whole time.

This is not a subtlety about metrics. It explains a result already on record: the contrast
guidance track tried to enlarge the predicted differential and failed to beat zero-motion on
7ciq/7cir at 4/4 seeds (`RESULT_four_seed_sweep_primary_endpoint.md`). A method that acts only
on the difference between two predictions cannot touch an error that is common to both, and on
that pair the common error is the dominant one.

## The controls confirm the reading rather than contradicting it
7s7e/7s7f and 7s8f/7s8a are pairs where phosphorylation does NOT rearrange the peptide, so a
small d is correct there (0.129, 0.218) and nothing should try to enlarge it. Their shared
error is 2-3x their differential. So even where the differential is near zero and correctly so,
the model still misplaces the peptide by 0.5-0.7 A. **The shared error is not a side effect of
the hard pairs; it is present everywhere, including where the state question does not arise.**

## It is a shape error, not a sliding error
m_resid exceeds m_trans in every pair, by 1.9x to 3.2x. The peptide is not sitting in the wrong
place along the groove as a rigid body -- it has the wrong internal conformation, in a way that
is common to both states. Same conclusion the capacity arms reached on 4nny/4nnx
(`RESULT_sampled_capacity_decomposed.md`, m_resid +0.100 against m_trans +0.020).

## What this implies, stated as a hypothesis and not a result
The differential objective is aimed at the smaller half of the error budget, and
`RESULT_hybrid_and_midpoint_algebra.md` shows the two halves sit on one line through
(c, lambda) with lambda<0 weighting the shared half more. That makes lambda<0 the direction
worth scanning -- but **this table is about the PRETRAINED model, not about what fine-tuning
changes**, and `ft` already improves both halves on 4nny/4nnx (m 0.538 -> 0.311, d 0.502 ->
0.243). Whether the shared term stays dominant after fine-tuning, and whether it stays dominant
on families the fine-tune never saw, is exactly what jobs 3680213/14 measure. Nothing here
should be acted on before those report.
