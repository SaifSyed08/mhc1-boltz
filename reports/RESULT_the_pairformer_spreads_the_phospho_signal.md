# Before the trunk, phosphorylation is strictly local; the Pairformer is what spreads it

Date: 2026-12-15, job 3682076 (3 minutes of A100 time). Pair 4nny/4nnx, pretrained
Boltz-1, keyed noise. Measured at the trunk-to-diffusion boundary, on the 8 peptide tokens
that have a one-to-one partner — i.e. every peptide residue EXCEPT the phosphosite, which
has none, because phosphorylation atom-tokenises it (see
`RESULT_phosphorylation_retokenises.md`).

```
[boundary] tensors crossing trunk -> diffusion, captured on 4nnx / 4nny:
   s_inputs   (1, 391, 455)  /  (1, 382, 455)
   s_trunk    (1, 391, 384)  /  (1, 382, 384)
   z_trunk    (1, 391, 391, 128) / (1, 382, 382, 128)

[donor delta at the peptide] relative L2 of (B - A) over patched positions:
   s_inputs   relative L2 = 0.0000e+00   <-- EXACTLY INERT
   s_trunk    relative L2 = 1.0128e-01
```

## What this says

**`s_inputs` is bit-identical between the two states at every peptide residue other than
the phosphosite.** Not small — exactly zero. The input embedder is a per-token function of
that token's own features, with no mixing across tokens, so a residue two positions from the
modification has identical features and therefore an identical representation. All of the
phosphorylation signal in `s_inputs` is confined to the phosphosite's own ten atom tokens.

**`s_trunk` differs by 1.01e-01 relative at those same positions.** So the Pairformer has
propagated the signal from the modified residue to its neighbours: a 10% relative change in
the single representation at residues whose own input features never changed.

The localisation is therefore clean, and it is not the localisation the project assumed:

| stage | does phosphorylation appear away from the site? |
|---|---|
| input embedder (`s_inputs`) | **no — exactly zero** |
| after the Pairformer (`s_trunk`) | **yes — 1.01e-01 relative** |

**The Pairformer is the component that turns a local chemical edit into a peptide-wide
signal.** Whatever is failing, it is not that the information stays pinned to the
phosphosite: by the time the diffusion module is conditioned, the whole peptide knows.

## What it does to the patching experiment

It kills one arm and justifies another:

* **`s_inputs` cannot be patched informatively at corresponding positions.** The difference
  there is exactly zero, so the patch is the identity and a null from it would mean nothing.
  The information lives precisely where the correspondence fails — the phosphosite's ten
  tokens. Testing that route requires a declared pooling rule over those ten, which is a
  choice to defend rather than a clean patch, and it is not in this run.
* **`s_trunk` is patchable and carries real signal**, so the dose ladder and the
  matched-norm random control are meaningful there. That is what job 3682090 is sampling.
* `z_trunk`'s delta was not computed in this job (the gate's loop covered only the two
  single representations); it is in the gate now and will be reported on the next run.

## Caveats

* **One pair, pretrained weights.** Whether a fine-tuned trunk spreads the signal more, less
  or differently is exactly the question the four-way splice asks, and is not answered here.
* **Relative L2 is a magnitude, not an effect.** 1.01e-01 says the Pairformer writes a
  substantial difference at the neighbouring residues; it does not say the diffusion module
  reads it, nor that reading it would move the peptide the right way. That is what recovery
  measures, and it is why this report claims propagation and not causation.
* **`feats` crosses the boundary too**, giving the diffusion module its own direct view of
  the phosphate atoms. So even a null from patching `s_trunk` would not show the trunk route
  is irrelevant — only that it is not sufficient on its own.
