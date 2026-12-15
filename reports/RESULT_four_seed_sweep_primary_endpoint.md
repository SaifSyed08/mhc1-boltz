# Four-seed sweep: on the primary endpoint, contrast guidance does not work
Job 3678731, 12 arms, rc=0, no `!!` lines, 4 fresh seeds (20261217-20) x {partner, w=0, w=2} on
7ciq/7cir and 7ciq/7dyn. Configuration frozen throughout, as agreed.

**The replication question was asked of the wrong metric. On the recovery metric 7cir passes
3 of 4 seeds; on the full-vector displacement error it is WORSE THAN PREDICTING NO MOTION at
4 of 4, both guided and unguided. Guidance also adds nothing to 7dyn: w=2 differs from w=0 by
+0.022, +0.014, +0.012 and -0.006 A across the four seeds, a mean of +0.011 A.**

## PRIMARY: full-vector displacement RMSE vs the zero-motion baseline (A)
| pair | seed | zero-motion | w=0 | w=2 | w=0 | w=2 |
|---|---|---|---|---|---|---|
| 7ciq/7cir | s17 | 1.843 | 1.978 | 2.323 | **WORSE** | **WORSE** |
| 7ciq/7cir | s18 | 1.843 | 1.969 | 2.500 | **WORSE** | **WORSE** |
| 7ciq/7cir | s19 | 1.843 | 1.934 | 2.376 | **WORSE** | **WORSE** |
| 7ciq/7cir | s20 | 1.843 | 1.897 | 2.375 | **WORSE** | **WORSE** |
| 7ciq/7dyn | s17 | 2.314 | 2.143 | 2.121 | better | better |
| 7ciq/7dyn | s18 | 2.314 | 2.207 | 2.193 | better | better |
| 7ciq/7dyn | s19 | 2.314 | 2.175 | 2.163 | better | better |
| 7ciq/7dyn | s20 | 2.314 | 2.228 | 2.234 | better | better |

`zero-motion` is the error of predicting that phosphorylation moves nothing. For 7cir,
**every arm at every seed is beaten by that**, and guidance makes it worse rather than better.
For 7dyn both arms beat it, but **guidance is not what beats it** -- the unguided prediction
already does, and w=2 is within 0.02 A of w=0 at every seed, in both directions.

## Why the recovery metric disagrees: the decomposition
| pair | seed | arm | RMSE | bias | sd | parallel | orthogonal |
|---|---|---|---|---|---|---|---|
| 7ciq/7cir | s17 | zero | 1.843 | 1.843 | 0.000 | 1.843 | 0.000 |
| | | w=0 | 1.978 | 1.837 | 0.733 | 1.767 | 0.888 |
| | | w=2 | 2.323 | 1.952 | 1.259 | **1.603** | **1.681** |
| 7ciq/7dyn | s17 | zero | 2.314 | 2.314 | 0.000 | 2.314 | 0.000 |
| | | w=0 | 2.143 | 2.092 | 0.466 | 2.091 | 0.468 |
| | | w=2 | 2.121 | 1.924 | 0.895 | 1.837 | 1.061 |

`RMSE - sqrt(bias^2 + var) = 0.0000` in every row, so the decomposition is exact.

Guidance does move the peptide along the right axis: 7cir's **parallel** error falls from 1.843
to ~1.60. It simultaneously creates an **orthogonal** error of ~1.70 where there was none, and
the orthogonal component is invisible to `proj` and `recovered` by construction. That is the
whole disagreement between the two metrics, and it is why the endpoint order was changed.

## SECONDARY: the recovery metric, for completeness
Per-seed mean projection (A), with the between-seed spread
(`scripts/analysis/between_seed.py`, 4 seeds):

| pair | arm | per-seed proj | mean | SD | mean - 2SE |
|---|---|---|---|---|---|
| 7ciq/7cir | w=0 | 0.109 0.159 0.150 0.196 | 0.154 | 0.036 | -- |
| 7ciq/7cir | w=2 | 0.386 0.224 0.335 0.434 | 0.345 | 0.090 | +0.254 (bar 0.285: **3/4 seeds**) |
| 7ciq/7dyn | w=0 | 0.240 0.158 0.215 0.152 | 0.191 | 0.043 | -- |
| 7ciq/7dyn | w=2 | 0.551 0.473 0.505 0.430 | 0.490 | 0.051 | +0.439 (bar 0.285: **4/4 seeds**) |

On this metric alone the earlier reading survives: 7dyn replicates at all four seeds, 7cir at
three of four with its lower confidence bound below the bar. **That reading is superseded by
the table above, not supported by it.** Reporting the recovery number without the
displacement error beside it is the error this project already made once
(`RESULT_displacement_vector_error.md`), and four more seeds do not fix it.

## What this settles
* **Contrast guidance is finished as a method.** Seven seeds in total (three earlier, four
  here) agree: it inflates the component along the experimental displacement while adding a
  larger error orthogonal to it, and on 7cir it is beaten by predicting no motion at all.
* **The unguided model already beats zero-motion on 7dyn** and guidance adds ~0.01 A. Whatever
  7dyn has, it is not something guidance supplied.
* The remaining positive from the whole guidance track is the ensemble-mean improvement on
  7dyn and 4nnx (`RESULT_oracle_interpolation_and_rigid_split.md`), which is small, and the
  diagnosis that the model under-produces the differential
  (`RESULT_the_model_underproduces_the_differential.md`), which is what the fine-tune track
  now attacks.

## Provenance
Job 3678731 was submitted before the audit fix to the scoring sections (blocker 13), so its
`rc=0` does not by itself prove the scorers ran. Checked by hand: 8 scored arms present
(4 seeds x {w0, w2}), each with a full contrast table, and the 4 partner arms are reference
arms that are not scored. Arm labels were read from the `================ <arm> UNGATED`
headers that precede each table, not inferred from ordering.

## Addendum: guidance also breaks backbone bonds, and that was hidden inside a bad denominator
`check_residue_bonds.py` counted "no modified residue" as a bond failure. On the 7ciq/7cir
pair that made the chemistry read **"fail any 61%"**, of which 50 points were simply 7ciq --
the UNMODIFIED member -- correctly reporting it has no phosphosite to measure. The tool now
reports bond failures and missing-phosphosite separately. With the denominator fixed:

| arm | N-CA bond failure, 7cir (phosphorylated member) |
|---|---|
| bp_r0 (unguided) | **8%** of 50 samples |
| bp_r2 (w=2) | **22%** of 50 samples |

Guidance nearly triples the rate at which the peptide's N-CA backbone bond falls outside its
allowed band. On n=50 each the standard errors are about 4 and 6 points, so the 14-point
difference is roughly 2 SE: **suggestive, one record, one arm pair, not a measured effect over
seeds.** It is reported because the direction agrees with the primary endpoint's decomposition
-- guidance adds ~1.7 A of error orthogonal to the experimental displacement, and bending
backbone bonds is one of the ways a model can move atoms in a direction the data does not ask
for.

**The predicate is calibrated.** Run against the crystal structures themselves
(`--truth 7cir,7dyn,4nnx runs/eval_val99/bp_r2`) it fails **nothing** on all three, so 0% is
attainable and the 8% and 22% are real departures from crystal-quality chemistry rather than
an over-strict band. A check that flagged the crystals could not have been read as a statement
about predictions at all.

The honest reading is: the chemistry evidence does not independently condemn guidance, but it
does not rescue it either, and the number that previously looked like a catastrophe (61%) and
the number that looks like a clean pass (8%) were the same measurement with different
denominators. To make this a result rather than an observation it would need the full seed set
scored the same way.
