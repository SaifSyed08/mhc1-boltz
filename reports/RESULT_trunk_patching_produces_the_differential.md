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

## Method note worth keeping

`--samples` was a dead argument in the first run (3682090): `replay()` reuses the kwargs the
real `forward()` built, and `model(feats)` outside the validation loop uses
`diffusion_samples=1`, so the job printed "12 conditions x 10 samples" and wrote ONE sample
per condition, leaving every bootstrap interval degenerate. It now overrides `multiplicity`
and ASSERTS that the returned sample count equals the requested one, so that cannot recur
silently. Generalised: **an argument that configures a replayed call must be checked against
the result, because a dead argument looks exactly like a working one.**
