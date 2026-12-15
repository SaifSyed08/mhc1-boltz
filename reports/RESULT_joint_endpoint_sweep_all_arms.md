# Every inference-time arm, judged on displacement AND chemistry together
40 arms with 7ciq/7dyn dumps were scored on full-vector displacement RMSE and on chemical
validity of the same samples. This is the consolidated answer to whether any training-free
intervention in this project works.

## The arms that keep their chemistry
| arm | 7ciq/7cir (zero 1.843) | 7ciq/7dyn (zero 2.314) | intact |
|---|---|---|---|
| bp_r0 -- unguided | 1.913 WORSE | 2.236 better | 98/100 |
| bp_r2 -- w=2 | 2.293 WORSE | 2.285 better | 99/100 |
| bp_p0cn -- w=0 + C-N projection | **1.906** WORSE | 2.208 better | 93/100 |
| rep_resid w0 (seed 15) | 2.051 WORSE | 2.156 better | 93/100 |
| rep_resid w2 (seed 15) | 2.352 WORSE | **2.125** better | 97/100 |
| rep_resid w0 (seed 16) | 2.052 WORSE | 2.223 better | 93/100 |

## The arms that do not
| family | disp 7ciq/7dyn | intact |
|---|---|---|
| contrast amplification (ctamp_w0..w4) | 2.206-2.474 | **2-16/100** |
| sigma-windowed contrast (ctwin_w2..w8) | 2.270-2.433 | **10-12/100** |
| keyed noise (keyed_on/off, pb_off) | 2.418-2.449 | **1-3/20** |
| carry/rigid projections (p2rc, p2plc, p2all) | **2.074-2.105** | **3-34/100** |
| bond-coords pilot (bon_coords_s1) | 2.562 | **3/40** |

**The best displacement scores in the entire sweep belong to the arms with the worst
chemistry.** p2plc (2.074) and p2rc (2.105) lead the table on displacement and are intact in
21/100 and 3/100 samples respectively.

## What this settles
1. **No arm beats zero-motion on 7ciq/7cir.** Not one of the forty. The closest is bp_p0cn at
   1.906 against 1.843. On that pair, predicting that phosphorylation moves nothing is still
   the best available answer.
2. **On 7ciq/7dyn the model does beat zero-motion**, by 0.03-0.19 A on a 2.314 A baseline --
   it removes perhaps 5-8% of the error. Every chemistry-passing arm does this, guided or not.
3. **The differences among the chemistry-passing arms are inside seed noise.** The four-seed
   measurement gives w0 2.143-2.228 and w2 2.121-2.234 on 7dyn; bp_r0's 2.236 and
   rep_resid_w2's 2.125 are the top and bottom of that same range. Nothing here is an effect.
4. **Chemical validity cleanly separates the two groups.** Unguided and lightly-projected arms
   sit at 93-99% intact; the whole amplification family sits at 1-16%. There is no middle.

**Conclusion: no training-free intervention tested in this project improves on the unguided
model once chemistry is held fixed.** The apparent winners were all molecules that had come
apart. That is why the capacity test is a TRAINING intervention, and why its evaluation now
carries a chemistry column.

## Method note
Chemistry is `check_chem_validity.py --dumps` over the same records as the displacement score
(phosbench_sw2 = 7cir, 7dyn), reported as intact/total samples. The predicate is calibrated:
it flags nothing on the crystal structures themselves. Arms with small denominators (/6, /20,
/40) had fewer records or samples dumped and are not comparable sample-for-sample with the
/100 arms; they are included because their validity rates are far enough from the others that
the denominator does not change the reading.
