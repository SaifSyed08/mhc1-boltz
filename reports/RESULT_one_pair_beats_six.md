# More prior knowledge is worse: one conserved pair beats six, reproducibly

Pre-registered expectation, committed before the jobs ran: because `v2` was
**super-additive** against its own single pairs, six family-conserved pairs
applied together should compose and beat the single best one. **Refuted at both
seeds.** Jobs 3673747/3673748, `N_msa 12424` and the seed verified in both logs,
n=10 per arm, position metric in the groove-180 frame.

## The result

| arm | n | seed | P error (Å) | pepCα |
|---|---:|---:|---:|---:|
| `g63_free_s202` | 10 | 202 | 2.874 ± 0.409 | 0.758 |
| **`g63_invariant`** (1 pair) | 10 | 202 | **2.338 ± 0.284** | 0.830 |
| `g63_stack6` (6 pairs) | 10 | 202 | 2.895 ± 0.287 | 0.906 |
| `g63_stack6_sham` | 10 | 202 | 2.812 ± 0.324 | 0.790 |
| `g63_free_s303` | 10 | 303 | 2.849 ± 0.272 | 0.997 |
| **`g63_invariant_s303`** | 10 | 303 | **2.304 ± 0.089** | 0.984 |
| `g63_stack6_s303` | 10 | 303 | 2.836 ± 0.276 | 1.160 |
| `g63_stack6_sham_s303` | 10 | 303 | 2.851 ± 0.291 | 0.982 |

| contrast | seed 202 | seed 303 |
|---|---|---|
| `stack6` − `free` | +0.021, p=0.90 | −0.013, p=0.92 |
| `stack6` − its own sham | +0.083, p=0.57 | −0.015, p=0.91 |
| **`stack6` − `invariant`** | **+0.557, p=8.3e-04** | **+0.532, p=3.2e-05** |
| `invariant` − `free` (reference) | −0.536, p=0.0056 | −0.545, p=3.2e-05 |

**Adding five more correct, family-conserved pairs to the one that works
destroys the effect completely.** The stack is statistically
indistinguishable from doing nothing *and* from its own sham, and it is
**significantly worse than the single pair at both seeds**. The backbone also
degrades (pepCα 0.758→0.906 and 0.997→1.160), so this is over-constraining, not
noise.

## What this means

The five added pairs are ones the model **already satisfies** (0.01–0.30 Å).
They were included precisely because I had retracted my "vacuity ceiling" after
`g63_invariant` — a pair the model also already satisfied — turned out to be the
best single restraint. That retraction was correct about `invariant`, but this
result recovers the vacuity intuition in a sharper and more useful form:

> **A demand the model already meets does not merely fail to help. Added
> alongside one that works, it DILUTES it to zero.**

This fits the channel's established character — it responds to the *content* of
the numbers rather than to satisfying them. Content that is redundant is still
content, and it competes. The practical rule is the opposite of "add all the
prior knowledge you have":

**Pick one well-chosen conserved pair. Do not stack.**

## Honest limits

- Six pairs at one spacing is a single point on a curve. I have not tested two,
  three or four pairs, so the dilution threshold is unknown.
- `v2`'s super-additivity (three pairs, oracle windows) and this
  sub-additivity-to-zero (six pairs, family windows) are not directly
  comparable: different pairs, different window provenance. Both stand as
  measured; the composition rule is **not** established in general.
- `stack6` also adds more constraint tokens than `invariant`. The sham controls
  token count *within* the stack, but the stack-vs-invariant contrast does not,
  so dilution and token count are not separated here.
