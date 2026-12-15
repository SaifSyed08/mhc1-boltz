# Patching the trunk's single representation produces a third of the real differential

Date: 2026-12-15. Jobs 3682110 (sampling, 25 samples per condition) and 3682151 (donor
deltas). Pair 4nny/4nnx, pretrained Boltz-1, keyed noise, one captured trunk state replayed
for every condition so all arms share their noise draw exactly.

## The result

Writing the PHOSPHORYLATED record's `s_trunk` into the UNMODIFIED record at its 8
corresponding peptide residues — changing nothing else — makes the diffusion module produce
a large, correctly-aimed fraction of the conformational difference the crystals show.

| condition | recovery | 95% CI | \|shift\| Å | cos |
|---|---|---|---|---|
| real, 4 positions | +0.2006 | [+0.1673, +0.2386] | 1.177 | **+0.858** |
| **real, 8 positions** | **+0.3364** | **[+0.2929, +0.3802]** | 2.209 | **+0.757** |
| random, 8 positions | +0.0458 | [+0.0353, +0.0577] | 0.435 | +0.508 |
| groove, 8 positions | +0.0008 | [+0.0005, +0.0010] | 0.007 | +0.545 |
| real, 1 position | +0.0016 | [+0.0006, +0.0029] | 0.048 | +0.143 |
| real, 2 positions | −0.0136 | [−0.0158, −0.0114] | 0.148 | −0.455 |

`recovery` = <pred_patched − pred_baseline, truth_B − truth_A> / |truth_B − truth_A|², with
|truth_B − truth_A| = 5.0931 Å over 9 positions (rms 1.6977 Å/atom).

**The trunk route is SUFFICIENT.** The information needed to produce a third of the
state-dependent conformation is present in `s_trunk`, and the diffusion module acts on it
when it is there. Whatever is failing in the end-to-end model, it is not that the trunk's
signal cannot reach or cannot drive the diffusion module.

## The specificity is strong, and the control is a real control

The obvious objection to the groove control is that it might be a second identity patch: the
phospho signal decays with distance, so if the donor delta at groove positions were ~0 then
"the groove does nothing" would be trivially true. It is not:

```
donor delta, s_trunk:   peptide positions  1.0128e-01   ->  peptide shift 2.209 A
                        groove  positions  3.3342e-02   ->  peptide shift 0.007 A
```

The groove patch imports **a third** as much difference and moves the peptide **316 times
less**. Per unit of imported signal that is about 100-fold specificity. So the effect is not
a response to perturbing the trunk; it is a response to perturbing the trunk *at the
peptide*.

## Three things this does NOT establish

**1. The dose ladder has a threshold, not a slope.** 1 position gives +0.0016, 2 positions
gives a *negative* −0.0136, and 4 jumps to +0.2006. Something changes between 2 and 4
patched residues and this report does not explain it. A monotone dose-response was the
prediction; it is not what came out, and the ladder is reported as it is.

**2. The random control is not matched on the quantity that matters, and its own cos is
high.** `_matched_random` matches the per-token norm of the difference in REPRESENTATION
space; that demonstrably does not carry over to coordinate space, where the real patch moved
2.209 Å and its matched twin 0.435 Å — 5×. Normalised by distance moved, real recovers
0.152 per Å against random's 0.105: only 1.45× better. And random's cos of **+0.508** at 8
positions is far from zero.

The honest reading is that **part of the alignment is a generic soft-mode response**: if the
true differential lies along a floppy direction of the peptide, perturbing the trunk at
peptide positions at all will partly move along it. The clean separation is at 4 positions
(real cos +0.858 vs random −0.270); at 8 it is only moderate. A control scaled to produce an
EQUAL output shift is the missing experiment and has not been run.

**3. Pretrained weights, one pair, 9 positions, one seed-set.** Whether a fine-tuned trunk
patches further, and whether any of this holds on 3fqt/3fqu or the Zhao records, is untested.

## What it says about the project's question

The model was never failing for lack of information. Three measurements now agree on that:
it ATOM-TOKENISES the modified residue (`RESULT_phosphorylation_retokenises.md`), the
Pairformer SPREADS that signal to the neighbouring peptide residues while the input embedder
keeps it strictly local (`RESULT_the_pairformer_spreads_the_phospho_signal.md`), and the
signal at the boundary is strong enough that transplanting it produces a third of the real
differential.

So the live hypothesis is no longer "the information is lost". It is that the pretrained
trunk does not write a LARGE ENOUGH difference on its own, or the diffusion module
under-reads the difference it writes. The four-way trunk/diffusion splice is the experiment
that separates those two, and `z_trunk` — whose peptide delta is 1.5495e-01, LARGER than
`s_trunk`'s 1.0128e-01 — is the other route that has not yet been patched.

---

## Addendum, job 3682152: all three tensors, and a correction to the specificity claim

### s_inputs is a perfect null, which validates the pipeline

Every `s_inputs` arm — real and random, at every dose — returned **exactly** `+0.0000`
recovery and `0.000` Å shift. The donor delta there is exactly zero (the input embedder is
per-token), so the patch is the identity, and the pipeline reproduced the baseline bit for
bit across 25 samples. That is the strongest available check that the replay machinery is
deterministic and introduces no spurious motion. `s_trunk` n8 also replicated
bit-identically across jobs: +0.3364, shift 2.209, cos +0.757.

### z_trunk carries MORE signal and does FAR less with it

| route | donor delta at the peptide | \|shift\| | recovery |
|---|---|---|---|
| s_trunk, n8 | 1.0128e-01 | **2.209** | **+0.3364** |
| z_trunk, n8 | **1.5495e-01** | 0.220 | +0.0233 |

The pair representation holds a *larger* difference between the two states and moves the
peptide **ten times less**: about 15-fold less output per unit of imported difference. So the
single representation is the effective route into the diffusion module, not the pair
representation, even though the pair representation knows more.

### CORRECTION: directional specificity is NOT established

The earlier version of this report treated the soft-mode worry as a caveat. With all doses in
hand it is a live alternative explanation for part of the claim, and this is the correction:

```
real_s_trunk_n4   +0.2006   shift 1.177   cos +0.858   rec/A +0.170
rand_s_trunk_n4   +0.0472   shift 0.319   cos +0.738   rec/A +0.148
rand_s_trunk_n8   -0.0323   shift 0.265   cos -0.572   rec/A -0.122
```

At n4 a RANDOM direction is nearly as aligned per unit of movement as the real one
(+0.148 vs +0.170). The random arms' cos swings from +0.738 to −0.572 across doses, which is
draw-to-draw variance, and with a single draw per dose it cannot be told apart from a real
directional effect. Job 3682169 re-runs with **8 independent random draws per dose** to
settle it; the published steering work nulls against 19 directions for this reason.

**Split the claim in two:**

* **Efficacy specificity — SOLID.** At matched representation-space norm the true difference
  moves the peptide 2.209 Å against random's 0.265–0.319 Å, about 7×. The true difference is
  a far more effective direction for driving the diffusion module, and most of the recovery
  advantage comes from this, not from better alignment.
* **Directional specificity — NOT ESTABLISHED** pending 3682169. *(Resolved below: refuted.)*

The groove control is unaffected by this and still stands: a third of the imported
difference, 316× less peptide motion.

---

## Resolution, job 3682169: eight independent random draws per dose

The one-draw control could not separate a real directional effect from draw variance. With
eight matched-norm draws at each dose it separates cleanly, and the answer revises the
mechanism rather than merely confirming the effect.

### The real patch beats every draw

| quantity | real | 8 random draws | real / best draw |
|---|---|---|---|
| recovery, n4 | **+0.2006** | mean −0.0212, best +0.0662 | **3.0×** |
| recovery, n8 | **+0.3364** | mean −0.0113, best +0.1041 | **3.2×** |
| \|shift\|, n8 | **2.209 Å** | mean 0.473, best 0.920 | **2.4×** |

8 of 8 draws fall below the real patch at both doses. The effect is real and it is specific.

### But it is specific in AMPLITUDE and SIGN, not in direction

```
rec/A, n8:   real +0.152     random  +0.152 +0.164 -0.127 -0.173 +0.118 -0.118 -0.142 -0.127
cos,   n8:   real +0.757     random  +0.720 +0.808 -0.604 -0.880 +0.560 -0.517 -0.674 -0.614
```

Per unit of movement the real patch is **indistinguishable from the null**: its rec/Å of
+0.152 sits squarely inside the random range of 0.118–0.173 in magnitude. And every random
draw produces a LARGE \|cos\| — 0.52 to 0.88 — but with random SIGN: three positive, five
negative, mean −0.150, against the real patch's reliable +0.757.

**The interpretation, which is better than the one it replaces.** The peptide has a dominant
soft deformation axis, and the true differential lies close to it. Any perturbation of
`s_trunk` at peptide positions therefore pushes the peptide along ±that axis, which is why a
random direction gets a high \|cos\| for free. What the phosphorylation signal uniquely
supplies is **how far to go and which way** — amplitude and sign — not the direction itself,
because the model already has that mode available.

This also explains the n2 anomaly without explaining it away: at low dose the sign is not yet
determined, so the patch can and does run backwards (−0.0136, cos −0.455, reproducibly).
Sign selection appears to need enough of the peptide patched, which is the threshold between
2 and 4 positions.

### Status of the two claims

* **Efficacy/amplitude specificity — ESTABLISHED.** 2.4× the best random shift, 3.2× the best
  random recovery, 8/8 below, with a proper null.
* **Directional specificity — REFUTED, not merely unproven.** The alignment per unit of
  movement is inside the null. The earlier version of this report claimed it; that claim is
  withdrawn.

### The n2 anomaly is deterministic, and unexplained

`real_s_trunk_n2` came out at −0.0136 with cos −0.455 in BOTH jobs — identical to four
decimal places. Patching two peptide positions reproducibly moves the peptide AWAY from the
phosphorylated conformation. It is not noise and this report does not explain it.

## This converges with the under-production result already on disk

`RESULT_the_model_underproduces_the_differential.md` measured, descriptively, that

    |D_A - D_B| / |xa - xb|  =  0.56-0.59  for 4nny/4nnx

i.e. the model produces a bit over half the MAGNITUDE of the true differential for this pair,
and much less where the true differential is large (0.13-0.16 for 7ciq/7dyn, 0.27-0.32 for
7ciq/7cir). It named the defect an amplitude deficit and said the ratio "gives the objective
a number to move".

The patching result says what that deficit IS, causally: the direction is already available
to the model as a soft deformation mode of the peptide, and the trunk signal's job is to
select the **amplitude and sign** along it. An amplitude deficit is exactly what you get when
the signal that sets amplitude is too weak. Two independent measurements, one descriptive and
one causal, agreeing on the same defect.

**One caution against generalising, from the same source.** `anm_linear_response.py` records
that for 7CIQ->7DYN the crystal displacement direction is nearly absent from Boltz's ensemble
(mean cosine 0.081 against a within-state null of 0.352) -- and that pair is also where the
model produces least of the differential (0.13-0.16). The soft-mode claim here is measured on
4nny/4nnx, where the model already produces 0.56-0.59 and which is TRAINING DATA. Whether the
true differential lies along an available soft mode is likely pair-dependent, and the two
numbers are not directly comparable in any case: ensemble variation is not perturbation
response. Job 3682183 patches 3fqt/3fqu, a pair the fine-tune never saw, as the first test.

## It replicates on 3fqt/3fqu, a pair the fine-tune never saw (job 3682183)

Same pretrained checkpoint, same protocol, 8 random draws, 25 samples. 3fqt/3fqu is held out
of the fine-tuning split, so this is the test of whether any of the above is an artefact of
measuring on training data.

| | 4nny/4nnx (trained) | 3fqt/3fqu (unseen) |
|---|---|---|
| \|true differential\| | 5.0931 Å (rms 1.698/atom) | 2.2649 Å (rms 0.755/atom) |
| donor delta, s_trunk at peptide | 1.0128e-01 | **1.0374e-01** |
| **real recovery, n8** | **+0.3364** [+0.2932, +0.3813] | **+0.1986** [+0.1669, +0.2320] |
| real \|shift\|, n8 | 2.209 Å | 0.988 Å |
| real cos, n8 | +0.757 | +0.447 |
| best of 8 random, n8 | +0.1041 | +0.0683 |
| **real / best random** | **3.2×** | **2.9×** |
| draws below real | 8/8 | 8/8 |
| groove control, n8 | +0.0008 (shift 0.007) | +0.0009 (shift 0.010) |

**The mechanism is not an artefact of training data.** On a held-out pair the real patch
still beats every one of 8 matched-norm random draws, by 2.9×, and still produces a fifth of
the true differential. The groove control is again essentially nil. The trunk writes almost
exactly the same magnitude of difference for both pairs (1.0374e-01 vs 1.0128e-01).

**And the amplitude-not-direction reading replicates too.** rec/Å for the real patch is
+0.201 against a random range of 0.000–0.260 in magnitude — inside the null again, exactly as
on the trained pair. So on both pairs the real patch wins on how far and which way, not on
alignment per unit of movement.

### Two differences worth noting

* **The trained pair is more responsive.** Nearly identical trunk differences (1.0374e-01 vs
  1.0128e-01) drive 0.988 Å on 3fqt/3fqu against 2.209 Å on 4nny/4nnx — 2.2× less. Both runs
  used the PRETRAINED checkpoint, so this is a property of the record, not of fine-tuning.
  Both peptides are 9-mers, so length does not explain it.
* **The soft mode is weaker here, which supports the pair-dependence caution above.** Random
  draws on 3fqt/3fqu give mean \|cos\| about 0.36 against 0.67 on 4nny/4nnx, and the real
  patch's cos drops from +0.757 to +0.447. The differential still lies partly along an
  accessible mode, but less dominantly — consistent with the ANM observation that for
  7CIQ->7DYN the crystal direction is nearly absent from the ensemble altogether.
* **The dose threshold moves later.** At n4 the unseen pair recovers only +0.0118 at cos
  +0.067, where the trained pair already had +0.2006 at cos +0.858. Sign selection needs more
  of the peptide patched on the unseen pair.

## Method note worth keeping

`--samples` was a dead argument in the first run (3682090): `replay()` reuses the kwargs the
real `forward()` built, and `model(feats)` outside the validation loop uses
`diffusion_samples=1`, so the job printed "12 conditions x 10 samples" and wrote ONE sample
per condition, leaving every bootstrap interval degenerate. It now overrides `multiplicity`
and ASSERTS that the returned sample count equals the requested one, so that cannot recur
silently. Generalised: **an argument that configures a replayed call must be checked against
the result, because a dead argument looks exactly like a working one.**
