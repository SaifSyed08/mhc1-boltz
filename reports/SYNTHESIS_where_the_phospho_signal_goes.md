# Where the phosphorylation signal goes, and where it stops

Synthesis of 2026-12-15. Every number below is from a job run today on LS6 and is recorded
with its own report; this file is the argument, not new data.

## The question

Boltz-1 fails to produce state-dependent conformations for phosphorylated MHC-I peptides.
For a year the working assumption has been some version of *the model does not know*, which
motivated the conditioning arms: add a per-token mask flagging the modified residue.

## The answer, in one line

**The model knows. It under-drives a deformation mode it already has, and fine-tuning fixes
that by overfitting the trunk — which is exactly why the fix does not transfer.**

## The chain

**1. Boltz does not need to be told which residue is modified. It re-tokenises it.**
4nny has 382 tokens and 3131 atoms; 4nnx has 391 and 3135. The peptide goes from 9 tokens to
18 over the same 9 residues, because the SER token becomes ten SEP atom tokens: 9 − 1 + 10.
`res_type` is identical at all 381 corresponding tokens. The information is structural, not a
flag. → `RESULT_phosphorylation_retokenises.md`

**2. Before the trunk the signal is strictly local; the Pairformer spreads it.**
At the trunk-to-diffusion boundary, over the 8 peptide residues that are NOT the phosphosite:

    s_inputs   relative L2 between states = 0.0000e+00   (exactly zero)
    s_trunk    relative L2 between states = 1.0128e-01

The input embedder is a per-token function, so a residue two positions away is bit-identical
in both states. The Pairformer is the component that makes the whole peptide know.
→ `RESULT_the_pairformer_spreads_the_phospho_signal.md`

**3. Transplanting the trunk's single representation CAUSES a large part of the real
differential — by setting amplitude and sign, not direction.**
Writing the phosphorylated record's `s_trunk` into the unmodified record at its peptide
residues, changing nothing else:

| | 4nny/4nnx (trained) | 3fqt/3fqu (held out) |
|---|---|---|
| recovery of the true differential | **+0.3364** [+0.2932, +0.3813] | **+0.1986** [+0.1669, +0.2320] |
| best of 8 matched-norm random draws | +0.1041 | +0.0683 |
| real / best random | 3.2× | 2.9× |
| draws below real | 8/8 | 8/8 |
| groove control | +0.0008 | +0.0009 |

But per unit of movement the real patch is INSIDE the random null (rec/Å +0.152 against
0.118–0.173; +0.201 against 0.000–0.260). Random draws earn a large \|cos\| with random sign.
So the peptide has a soft deformation mode the differential lies near, and the phospho signal
supplies how far and which way. → `RESULT_trunk_patching_produces_the_differential.md`

**4. Fine-tuning's gain is in the trunk, and so is all of its damage.**
Four-way trunk/diffusion splice; the PP control reproduced `zeroshot` bit for bit
(max\|diff\| = 0.000e+00 over 200 samples).

| | trained pair | held-out pair |
|---|---|---|
| ft trunk + pretrained diffusion | −0.4701 displacement (**96.3%** of ft's gain) | **+0.0743 WORSE** (124% of ft's damage) |
| pretrained trunk + ft diffusion | −0.0522 (10.7%) | −0.0103 n.r., **total −0.0489 BETTER** |
| ft (both) | −0.4880 | +0.0598 WORSE |

The fine-tuned diffusion module on a pretrained trunk is the only arm in the project that
resolves as better on an unseen pair's total error.
→ `RESULT_the_trunk_carries_recall_the_diffusion_carries_transfer.md`

**5. It converges with a measurement already on disk.**
`RESULT_the_model_underproduces_the_differential.md` found
`|D_A − D_B| / |xa − xb|` = 0.56–0.59 for 4nny/4nnx and called it an amplitude deficit. An
amplitude deficit is what a too-weak amplitude-setting signal produces. Descriptive and
causal measurements, different instruments, same defect.

## What this session invalidated

**Every sampled result from a conditioning arm is untested, not refuted.**
`attach_phospho_conditioning` installs runtime forward hooks and is called only from the
training script, so evaluation loaded a stock `Boltz1` and Lightning dropped the three
conditioning tensors while exiting 0 — the warning appears in exactly those arms' logs and no
others. It had also barely trained (weight-norm ratio 3.6e-05). `both` and `diff` consequently
agree to 1e-4 on both endpoints. `zeroshot`/`ft`/`diff` have no such pathway and are
unaffected. → `RESULT_conditioning_was_never_live.md`

Finding 1 also explains why a null from the mask would have been uninformative anyway: the
mask adds a bit for something the model represents with ten tokens.

## What was retracted within the session

* **Directional specificity of the patch.** Claimed on a one-draw control; refuted by eight
  draws, which put the real patch inside the null on alignment per unit of movement. Amplitude
  and sign specificity stand.
* **The three-tensor boundary.** It is five: `s_inputs`, `s_trunk`, `z_trunk`,
  `relative_position_encoding` and `feats`. `feats` matters — it gives the diffusion module its
  own direct view of the phosphate atoms, which bounds every conclusion from patching s/z to
  "the trunk route is sufficient" rather than "necessary".

## Open, and needing a decision

1. **Fine-tune the diffusion module with the trunk frozen.** The direct prediction of finding
   4: keep the transferable part, drop the damage. ~4 min training + ~12 min eval. NOT
   launched — tuning is on hold by instruction.
2. **The conditioning line**: re-run with `--cond-lr` large enough to leave zero and the
   attach fixed at eval, or leave parked as untested. Finding 1 argues it was redundant.
3. **A fixed sham permutation** held across all 200 steps, to separate "wrong target" from
   "inconsistent target" — still confounded.

## Honest limits

* **Two pairs.** 4nny/4nnx is training data; 3fqt/3fqu is held out of the fine-tune but
  predates Boltz's pretraining cutoff. The Zhao records are untouched by the patching work.
* **Pair-dependence is real and visible.** The soft mode is weaker on 3fqt/3fqu (random mean
  \|cos\| ≈ 0.36 vs 0.67) and the ANM work records that for 7CIQ→7DYN the crystal direction is
  nearly absent from the ensemble. The mechanism should not be assumed to hold family-wide.
* **One fine-tuned donor** in the splice, trained on one pair.
* **Chemistry is unimproved throughout.** 113/200 intact for the best splice arm. Everything
  here reallocates error between the budget's halves; none of it fixes bond geometry.
* **`feats` route untested**, and untestable by patching s/z, because the unmodified record
  has no phosphate atoms to describe.
