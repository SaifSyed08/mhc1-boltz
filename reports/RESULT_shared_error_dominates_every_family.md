# The shared error is the bigger problem in most families
**READ THIS CORRECTION BEFORE THE TABLE.** Every number in the main table below comes from
KEYED-NOISE arms, which suppress the differential component and leave the shared one untouched
(`RESULT_keyed_noise_splits_the_project_in_two.md`). The ratios are inflated in favour of the
shared term. Recomputed on the unkeyed pretrained model (`capeval_zeroshot`: same weights, 50
samples, single job):

| pair | keyed m/d | **unkeyed m/d** | shared > differential? |
|---|---|---|---|
| 7ciq/7cir | 1.97 | **1.79** | yes |
| 7ciq/7dyn | 0.91 | **0.84** | **NO -- the differential is larger** |
| 4nny/4nnx | 1.11 | **1.07** | yes, but near 1:1 |
| 7s7e/7s7f | 3.94 | **1.68** | yes |
| 7s8f/7s8a | 3.13 | **2.55** | yes |

**CORRECTION TO THIS CORRECTION.** I presented the unkeyed column as the honest one. It is the
contaminated one. Unkeyed sampling gives the two states different noise on every shared atom
(phosphorylation adds four atoms and upstream draws noise by POSITION in the stream), so an
unkeyed d is the real differential PLUS a full noise re-draw, measured at a run-to-run median of
0.171 A in `RESULT_keyed_noise_instrument.md`. The keyed instrument holds the noise field fixed
so that the null is zero by construction.

**So the KEYED column is the measurement and the main table below stands.** The unkeyed column
is useful only as a measure of how much noise contaminates an unkeyed comparison -- on
7s7e/7s7f that is 0.260 - 0.129 = 0.131 A, consistent with the 0.171 A figure.

What this means for the finding: keyed ratios 0.91-3.94x, shared exceeding differential in 4 of
5 pairs. The exception is real and worth keeping -- **on 7ciq/7dyn the differential IS the larger
component (0.91x)** -- and on 4nny/4nnx the two are near parity (1.11x). "Dominates" is still
too strong as a universal claim, but for the reason that two pairs are near or below parity, NOT
because the keyed numbers were inflated.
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
| 3fqt/3fqu* | 0.971 | 0.475 | **0.662** | 0.382 | 0.335 | 0.564 | marginal |

*3fqt/3fqu is not in `bp_r0`'s record set, so it is measured on `ctamp_w0`, the UNGUIDED member
of the amplitude sweep. That is only usable if it reproduces `bp_r0` elsewhere, so it was
checked on both shared pairs first rather than assumed:

| pair | arm | rmsA | rmsB | m | d |
|---|---|---|---|---|---|
| 4nny/4nnx | bp_r0 | 0.733 | 0.726 | 0.543 | 0.490 |
| 4nny/4nnx | ctamp_w0 | 0.733 | 0.710 | 0.540 | 0.480 |
| 7ciq/7cir | bp_r0 | 1.830 | 2.319 | 1.864 | 0.947 |
| 7ciq/7cir | ctamp_w0 | 1.830 | 2.309 | 1.861 | 0.942 |

Every quantity agrees to within 0.016 A -- the same weights under a different sampling seed --
so `ctamp_w0`'s 3fqt/3fqu row stands as a pretrained measurement.

## The shared term is larger than the differential term in five of six pairs
And in the sixth (7ciq/7dyn) they are comparable. **On 7ciq/7cir the model misplaces the pair as
a whole by 1.864 A -- more than the entire true state difference, which is 1.843 A** (that is
what the zero-motion baseline measures). The project has spent its effort on the differential
while the common position was the larger error the whole time.

This is not a subtlety about metrics. It explains a result already on record: the contrast
guidance track tried to enlarge the predicted differential and failed to beat zero-motion on
7ciq/7cir at 4/4 seeds (`RESULT_four_seed_sweep_primary_endpoint.md`). A method that acts only
on the difference between two predictions cannot touch an error that is common to both, and on
that pair the common error is the dominant one.

One asymmetry worth recording from the new row: on 3fqt/3fqu the UNMODIFIED state is predicted
much worse than the phosphorylated one (0.971 against 0.475). The same direction appeared in the
capacity ladder above sigma=8 (rmsdB 0.78-1.03 against rmsdA 1.26-1.58) and in the 7ciq/7cir
cross-error result. Three independent appearances of "the model handles the phosphorylated state
better than the unmodified one" is now a pattern rather than a coincidence, and it is the
opposite of what a model that ignores the modification would do.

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
