# Oracle analysis, properly controlled: the conformer is available, the state contrast is not

Saif required two metrics the earlier analysis lacked: minimum groove-frame RMSD
to each state's crystal from its own ensemble, and **best achievable displacement
error including magnitude** rather than cosine alone. Both are below, with a
matched control that changes the reading.

Job 3674992, 11 pairs, 10 samples per record, groove-superposed, pretrained
checkpoint.

## 1. Minimum groove-frame RMSD to each state's crystal

| pair | record | **own** | other | margin | closer to own |
|---|---|---:|---:|---:|---:|
| 3fqt/3fqu | 3fqt | 0.664 | 0.325 | −0.339 | 0/10 |
| | **3fqu** | **0.348** | 0.703 | +0.354 | 10/10 |
| 4nny/4nnx | **4nny** | **0.398** | 0.930 | +0.532 | 9/10 |
| | **4nnx** | **0.557** | 0.864 | +0.307 | 8/10 |
| 4no0/4no2 | 4no0 | 1.709 | 0.649 | −1.060 | 0/10 |
| | **4no2** | **0.565** | 1.808 | +1.243 | 10/10 |
| 7ciq/7cir | **7ciq** | 1.235 | 2.267 | +1.032 | 10/10 |
| | 7cir | 1.401 | 1.073 | −0.328 | 2/10 |
| 7ciq/7dyn | 7ciq | 1.235 | 0.557 | −0.677 | 2/10 |
| | **7dyn** | **0.517** | 1.044 | +0.527 | 9/10 |

**The phosphorylated member usually recovers its own crystal** — 0.348, 0.557,
0.565, 0.517 Å, with 8–10 of 10 samples closer to their own state than to the
partner's. **For 7DYN the ensemble reaches 0.517 Å of the 7DYN crystal.** The
target conformer is present and selectable.

**The unphosphorylated member usually does not**, and fails specifically by
sitting closer to the *phosphorylated* crystal: 3fqt 0.325 vs 0.664 to its own;
4no0 0.649 vs 1.709; 7ciq 0.557 from 7DYN vs 1.235 from itself.

## 2. Best achievable displacement error, with magnitude and a matched control

`best-err` is the oracle over all ~100 cross-state sample pairs of
RMS |d_pred − d_xtal|. `do-noth` is the error of predicting no motion at all.
**`within-ctl` is the same oracle over SAME-record sample pairs**, which carry no
state information — the order-statistic null, since a minimum over 100 pairs from
a diverse ensemble scores well by chance alone.

| pair | do-noth | best-err | best-mag | cos | **within-ctl** | verdict |
|---|---:|---:|---:|---:|---:|---|
| **4nny/4nnx** | 1.698 | **0.563** | 1.401 | 0.952 | 0.944 | **beats do-nothing by 67% and its control** |
| 4no0/4no2 | 2.540 | **1.770** | 1.448 | 0.736 | 1.880 | beats both, by 0.11 Å over control |
| 3fqt/3fqu | 0.755 | 0.410 | 0.626 | 0.840 | **0.270** | control wins — ensemble diversity |
| 7ciq/7cir | 1.843 | 1.174 | 1.859 | 0.799 | **1.112** | control wins |
| **7ciq/7dyn** | 2.314 | 1.317 | 1.411 | 0.859 | **1.180** | **control wins** |
| 4no5/4no3 | 0.504 | 0.481 | 0.672 | 0.700 | **0.375** | control wins |
| 3fqw/3fqx, 5iek/5ieh, 7s7e/7s7f, 7rzd/7rzj, 7s8f/7s8a | ≤0.29 | — | — | — | — | worse than predicting no change |

**Only 2 of 11 pairs show a displacement signal that survives its own control**, and
one of those (4no0/4no2) survives by 0.11 Å. **For our target the within-state
oracle (1.180 Å) is BETTER than the cross-state oracle (1.317 Å)** — taking two
samples of the *same* record approximates the crystal displacement better than
taking one from each state. The apparent 43% gain and the 0.859 oracle cosine are
ensemble diversity, not state sensitivity.

## The precise diagnosis these two tables jointly support

Both are true at once, and they are consistent:

> **The correct phosphorylated conformer is present and selectable — 0.517 Å for
> 7DYN, with 9 of 10 samples on the right side. What is absent is the state
> CONTRAST: the model places the unmodified peptide near the phosphorylated
> conformation too, so the difference between the two ensembles carries no
> information about phosphorylation.**

This resolves the apparent conflict between the two analyses. Both ensembles sit
near the same end of the crystal displacement vector; each is individually close
to one crystal, and their difference is uninformative.

## What this means for the fixes
* **Per-state structure selection is viable** for the phosphorylated member — the
  conformer is there. That is a real, if narrow, opening.
* **State discrimination is the actual failure**, and it is concentrated on the
  *unmodified* member. Any fix should be judged on whether it moves the unphospho
  prediction away from the phospho conformation, which is the opposite of how this
  project has been framing the problem.
* 4NNY/4NNX remains the only unambiguous success and is still **not replicated at a
  second seed**; every structural explanation for it has come back null.

## Limits
* Oracles are optimistic by construction — a floor on a perfect selector, not what
  any computable score achieves.
* n = 11 pairs, 6 informative; 10 samples each.
* All records are train-or-validation era; no absolute accuracy claim.
* `within-ctl` is itself a minimum over ~90 pairs, so it is a strong null; a pair
  beating it by 0.11 Å should not be called a result.
