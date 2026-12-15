# The ensemble-mean hybrid, and why a midpoint penalty adds no capability

## 1. The chemistry predicate is VALIDATED, with its thresholds untouched
`check_chem_validity.py --calibrate 4nny,4nnx` runs the predicate on the crystals themselves.
Both pass on the ORIGINAL windows -- C-N 1.20-1.45 A and phosphoester O-P 1.35-1.75 A were not
widened, moved or fitted to admit anything.

So the failure rates measured on the capacity arms ARE statements about the models:

| arm | intact |
|---|---|
| sham | 63/100 |
| ft | 57/100 |
| zeroshot (pretrained) | 52/100 |
| **diff** | **47/100** |

`diff` has the worst chemistry of the four, and `ft` is better than it. Together with the
sampled displacement (0.491 vs 0.504) and the per-state RMSD, **`ft` beats `diff` on all three
endpoints.** The caveat in `RESULT_sampled_capacity_decomposed.md` that this column was
unusable is now lifted; two bugs had to be fixed first (`read_truth` indexed truth in source
space when `Rec.true` is dump space, and the verdict printed a reassuring "ok" after reporting
both crystals unreadable).

## 2. The hybrid: ft's midpoint with diff's displacement
    M_ft = (A_ft + B_ft)/2        D_diff = B_diff - A_diff
    hybrid_A = M_ft - D_diff/2    hybrid_B = M_ft + D_diff/2
on the 66 peptide atoms present in both records (9 residues; the states differ in atom count
because the phosphate exists in only one, so the midpoint is undefined outside the shared set).

| structure | rmsA | rmsB | shared m | diff d |
|---|---|---|---|---|
| ft mean | 0.402 | 0.475 | 0.278 | 0.341 |
| diff mean | 0.415 | 0.507 | 0.361 | 0.289 |
| **HYBRID** | **0.358** | **0.441** | 0.278 | 0.289 |

It inherits exactly what it was built to inherit, and **beats both parents on per-state RMSD**.
Bootstrap over 2000 resamples of the 50 samples, resampling BOTH arms:

    hybrid - ft, state A : -0.0422 A   95% CI [-0.0695, -0.0145]
    hybrid - ft, state B : -0.0331 A   95% CI [-0.0588, -0.0089]
    better on BOTH states in 99.1% of resamples

Chemistry, as far as it was tested: 0 of 8 C-N bonds outside the window in either hybrid state,
worst 1.242/1.272 against ft's 1.246/1.269 and the crystals' 1.337/1.349.

**The phosphoester O-P bond was NOT tested on the hybrid, and cannot be.** The midpoint is
defined only on atoms present in both records, and the phosphate exists in just one of them
(4nnx), so it is outside the 66-atom shared set the hybrid is built on. "Chemistry survives the
recombination" therefore covers the peptide backbone and nothing else -- and the phosphate is
precisely the group whose geometry the guidance track kept breaking (`bp_p2plc`: 21/100 intact
with a DETACHED phosphate). A hybrid that is sound on C-N says nothing about it.

Closing that would mean carrying each state's own phosphate through unchanged, which makes the
hybrid a different construction from the one specified -- so it is recorded as an untested gap
rather than patched over.

### Three limitations, none of which the numbers above show
* **Mean structures are not predictions.** Averaging 50 samples contracts every C-N bond by
  ~0.07-0.10 A against the crystal. All three means are affected equally, which is why ft mean
  and diff mean are reported here and the per-sample numbers from the other report are NOT
  comparable to these. Note the regime flips the ranking: on mean structures `diff` beats `ft`
  on d (0.289 vs 0.341), the opposite of the per-sample result (0.247 vs 0.243).
* **It is not a model.** You cannot sample from it. It needs both checkpoints and a forward
  pass from each.
* **It is partly oracle-informed.** Which arm supplies which half was decided by comparing
  against the truth. The hybrid is therefore closer to an upper bound on what a reweighting
  could buy than to a method.

## 3. A midpoint penalty is EXACTLY a reweighting of the two existing terms
Because |e_A|^2 + |e_B|^2 = 2|m|^2 + 2|d|^2 and |e_B - e_A|^2 = 4|d|^2, any objective of the
form alpha*|m|^2 + beta*|d|^2 can be written in the terms already implemented:

    alpha*|m|^2 + beta*|d|^2  ==  c * L_struct  +  lambda * L_diff
    with   c = alpha/2        and   lambda = (beta - 2c)/4

Verified numerically to machine precision at five (alpha, beta) pairs. Reading off the line:

| objective | c | lambda |
|---|---|---|
| ft (structure only) | 1 | 0 |
| diff (structure + differential) | 1 | +1 |
| **midpoint-weighted, alpha=2 beta=1** | **1** | **-0.25** |
| midpoint-weighted, alpha=6 beta=2 | 3 | -1 |

**So a midpoint penalty introduces no new capability and needs no new loss.** The whole family
is one line through (c, lambda), and since the learning rate absorbs the overall scale there is
exactly ONE free parameter: the ratio. `ft` sits at lambda=0, `diff` at lambda=+1, and the
region the decomposition points at -- more weight on the shared term than on the differential --
is lambda<0, which the EXISTING `--diff-scale` flag already reaches with a negative value.

A guard worth stating: beta = 2c + 4*lambda must stay >= 0, or the objective rewards
displacement error outright. At c=1 that bounds lambda >= -0.5.

## 4. Priority, as instructed: generalisation before any new objective
Jobs 3680213 (`ft`) and 3680214 (`zeroshot`) are evaluating the 4nny/4nnx-trained checkpoints on
`phosbench_bp9` -- 7ciq/7cir, 7ciq/7dyn, 7s7e/7s7f, 7s8f/7s8a, with 4nny/4nnx retained as the
in-sample reference. Every one of those four families is UNSEEN by the fine-tune, and 4nny/4nnx
is additionally pre-cutoff and inside Boltz-1's own training data. If `ft`'s gain does not
survive on unseen families, the lambda line is not worth scanning at all.
