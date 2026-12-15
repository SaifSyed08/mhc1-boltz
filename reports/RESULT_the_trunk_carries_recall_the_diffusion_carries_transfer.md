# The trunk carries the recall gain AND the transfer damage; the diffusion module carries what generalises

Date: 2026-12-15, job 3682011. Four-way trunk/diffusion splice, keyed noise, 50 samples, one
identical 4-record eval set, paired bootstrap against the pretrained arm.

## The compatibility control passed exactly

`PPs` = pretrained trunk + pretrained diffusion, written and reloaded through the splicer,
reproduces the `zeroshot` arm **bit for bit**:

```
4nny  pred (50, 3131, 3)  max|diff| = 0.000e+00   true identical
4nnx  pred (50, 3135, 3)  max|diff| = 0.000e+00   true identical
3fqt  pred (50, 3126, 3)  max|diff| = 0.000e+00   true identical
3fqu  pred (50, 3130, 3)  max|diff| = 0.000e+00   true identical
```

Zero on every one of 200 samples. The splice is faithful, so `FP` and `PF` mean what they say.

## The decomposition

`F` = fine-tuned donor, `P` = pretrained. First letter trunk, second diffusion.
Negative is better. All against `PP`.

### Trained pair, 4nny/4nnx

| arm | displacement | 95% CI | total error | 95% CI |
|---|---|---|---|---|
| **FP** (ft trunk, pre diffusion) | **−0.4701** | [−0.5071, −0.4337] | **−0.7067** | [−0.7881, −0.6252] |
| PF (pre trunk, ft diffusion) | −0.0522 | [−0.0625, −0.0415] | −0.1661 | [−0.1951, −0.1393] |
| FF (= `ft`) | −0.4880 | [−0.5290, −0.4478] | −0.7663 | [−0.8552, −0.6833] |

**The trunk carries 96.3% of fine-tuning's differential gain** (0.4701 / 0.4880) **and 92.2%
of its total-error gain** (0.7067 / 0.7663). The diffusion module carries 10.7% and 21.7%.

### Unseen pair, 3fqt/3fqu

| arm | displacement | 95% CI | verdict | total error | verdict |
|---|---|---|---|---|---|
| **FP** (ft trunk) | **+0.0743** | [+0.0338, +0.1255] | **WORSE** | +0.0600 | not resolved |
| **PF** (ft diffusion) | −0.0103 | [−0.0235, +0.0005] | not resolved | **−0.0489** | **BETTER** |
| FF (= `ft`) | +0.0598 | [+0.0165, +0.1091] | WORSE | +0.0202 | not resolved |

**The damage transfers with the trunk, not the diffusion module.** `ft` degrades the unseen
pair's differential by +0.0598; the trunk alone degrades it by **+0.0743**, i.e. 124% of it —
the trunk accounts for all of the harm and slightly more. The fine-tuned diffusion module on
a pretrained trunk is not resolved on the differential and is the **only arm in the entire
project that resolves as better on the unseen pair's total error**.

## What this means

The two halves of the model learned different things from the same gradient:

* **The trunk fitted the pair.** Almost the whole recall gain, and none of it generalises —
  worse, it is the sole carrier of the transfer damage. This is the recall/generalisation
  split the phosbench landmine warns about, now localised to a component rather than
  inferred from a benchmark partition.
* **The diffusion module learned something transferable.** A small gain where the trunk gets
  a large one, no harm off-distribution, and a resolved improvement on unseen total error.

It also sits consistently with the patching result
(`RESULT_trunk_patching_produces_the_differential.md`): transplanting `s_trunk` produces a
third of the true differential, so the trunk is the lever — which is exactly why fine-tuning
moves it hardest and why overfitting it costs the most.

## The obvious next experiment, and it is one line

**Fine-tune the diffusion module with the trunk frozen.** The splice says that arm should
keep the transferable part and drop the damage. It is a ~4-minute training run plus a
~12-minute eval, and it is the direct causal test of everything above rather than another
tuning sweep. NOT LAUNCHED: tuning is on hold by instruction, so this is a recommendation
awaiting a decision, not a queued job.

## Limits

* **The contributions are not additive.** FP + PF on the trained pair is −0.8728 against FF's
  −0.7663, so the two overlap substantially; "96.3% + 10.7%" describes each arm alone, not a
  partition of the gain.
* **One fine-tuned donor, two pairs.** The donor is the `ft` arm trained on 4nny/4nnx. Whether
  a donor trained on more pairs splits the same way is untested, and 3fqt/3fqu is a single
  unseen pair that happens to predate Boltz's pretraining cutoff.
* **`distogram_module` rode with the trunk** in every splice, which is harmless — it is
  bit-identical between the donors and has no path to the coordinates — but it is stated
  rather than assumed.
* **Chemistry is not improved by either half**: 113/200 intact for FP, 101/200 for PPs. The
  splice reallocates error; it does not fix geometry.
