# `ft` and `diff` are TIED on the differential endpoint
Paired per-sample comparison on the sampled ensembles, 4nny/4nnx, n=50 matched samples
(`scripts/analysis/paired_arm_diff.py`).

    ft    RMSE 0.4912   mean 0.4854
    diff  RMSE 0.5036   mean 0.4949

    unpaired difference of RMSEs : +0.0124 A   (SE if independent: 0.0172)
    PAIRED mean(diff - ft)       : +0.0095 A   95% CI [-0.0038, +0.0223]  SE 0.0067
    samples where diff is better : 24/50
    VERDICT: NOT RESOLVED at 95%

24 of 50 is a coin flip. **The claim "ft beats diff on the sampled displacement error" is not
supported.** They are indistinguishable on the quantity the differential loss exists to improve.

## Why this is the right analysis, and a distinction I had conflated
Pairing removes 61% of the independent spread (sd 0.0474 against 0.1214 expected if the arms
were independent), taking the SE from 0.0172 to **0.0067**. That is a 2.6x gain in resolution and
it is what makes a 0.01 A question answerable at all.

**ARM-to-arm pairing does not need keyed noise. STATE-to-state matching does.** I had treated
these as the same thing and claimed the paired comparison required the keyed re-run. It does not:
`ft` and `diff` were sampled from the same seed on the SAME records, and a record has a fixed
atom count, so upstream's position-indexed `torch.randn` delivers the identical noise stream to
both arms. The coupling check confirms it empirically at 0.391. Keyed noise is required for the
OTHER comparison -- between the unmodified and phosphorylated members of a pair -- because
phosphorylation adds four atoms and shifts every subsequent draw.

The coupling check exists so this is measured rather than assumed: a value near 1.0 means the
arms share no noise field and the paired interval is void. It reported 0.391 here.

## What `ft` is still better at, and by how much
The tie is specific to the differential. From the decomposition
(`RESULT_sampled_capacity_decomposed.md`), with the two halves of the error budget:

| quantity | ft | diff | difference |
|---|---|---|---|
| differential d | 0.243 | 0.247 | +0.004 -- **tied, as above** |
| shared m | 0.311 | 0.407 | **+0.096** |
| rmsA | 0.349 | 0.450 | +0.101 |
| rmsB | 0.434 | 0.500 | +0.066 |
| chemistry intact | 57/100 | 47/100 | -10 |

So the honest summary is: **`diff` pays 0.10 A of shared error and 10 points of chemistry for
nothing measurable on the differential.** That is a clear argument against the differential loss
as implemented -- stronger than "ft wins narrowly", because the cost is resolved and the benefit
is not.

These per-state and shared figures have not themselves been put through the paired test. Their
differences are 7-15x the paired SE of the differential comparison, so they are very unlikely to
be noise, but "very unlikely" is not the same as measured and they are flagged accordingly.
