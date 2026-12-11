# "Boltz-1 builds a chemically perfect phosphate" is not a finding. Retracted.

2026-12-11, zero GPU, `scripts/rigid_group_test.py` on the 20-sample arms
already on disk (`runs/chem_intervention_n20/pre`). No new inference.

## What I claimed, and why it had to be tested

Earlier today I measured Boltz-1's phosphate groups, found every P-O bond in
1.465-1.593 A and every O-P-O angle in 104.9-113.3 deg, and wrote that the model
"builds a chemically perfect phosphate and still cannot place it -- the chemistry
is rendered correctly and then ignored contextually."

That sentence has an obvious kill shot: **so what, you handed it the bond
lengths.** A non-standard residue enters Boltz as per-atom tokens built from its
CCD reference conformer, so ideal internal geometry could be correct by
construction. Accuracy against an ideal cannot tell "the model got it right"
from "the model copied it", because both land on the ideal. **Variance can.**

## The measurement

Sample-to-sample SD of internal coordinates (bond lengths, bond angles) against
SD of placement coordinates (chi1, chi2 torsions, circular SD), for the
phosphate and for standard-residue control groups **in the same files**.

First pass compared SEP against ASP/GLU/PHE anywhere in the structure. That is
confounded: the SEP is always in the peptide while ASP/GLU/PHE are mostly in the
ordered MHC, so it mixes "frame-free tokenization" with "floppy peptide vs
ordered protein". The matched comparison restricts to the peptide chain
(`--peptide-only`), where SEP and its controls share one environment and differ
only in how they are tokenized.

### Matched, all within the peptide (scaffold RRFSRSPIRR), 20 samples

| group | bond SD (A) | angle SD (deg) | placement torsion SD (deg) |
|---|---|---|---|
| **SEP phosphate** (40 res) | 0.0157 - 0.0225 | 1.13 - 1.98 | 27.6 (chi2), 48.8 (chi1) |
| ARG side chain (100 res) | 0.0087 - 0.0171 | 0.52 - 0.67 | 54.0 (chi1), 89.6 (chi4) |
| PHE backbone (20 res) | 0.0023 - 0.0029 | 0.30 | 0.70 |

## Three conclusions, and the first one is the point

**1. The original claim is retracted. It was empty, not merely narrow.**
Near-ideal MEAN internal geometry is true of every group measured -- the
phosphate, the arginine side chain, the phenylalanine backbone. "Ideal internal
geometry" is what every residue gets from a reference-conformer-based build, so
observing it on a phosphate says nothing specific about phosphates and nothing
at all about what the model learned. It is not a model achievement and must not
go on a slide as one.

**2. It is also not a rigidly pasted conformer, which was the other hypothesis.**
If the phosphate were copied in as a rigid body its internal SD would be ~0. It
is 0.016-0.023 A, about **7x** the in-chain backbone floor of 0.0023-0.0029 A.
The model does rebuild the group each time, with scatter. Both the "perfect
chemistry" story and the "pasted conformer" story are wrong.

**3. The internal-variance gap is real but WEAK, and does not support a
mechanism claim at this n.** Against whole-protein controls the phosphate looked
~3x noisier internally; against the matched in-chain side chain the gap falls to
~1.6x on bonds and ~2.5x on angles, and ARG's own distal CD-NE bond (0.0171 A)
is nearly as noisy as the phosphate's P-O bonds. Distal side-chain atoms are
noisy in general. **This is suggestive of frame-free per-atom construction, not
evidence for it.** Anyone quoting the 3x is quoting the confounded comparison.

## What this does to the deck

It removes a headline rather than supplying one, which is the correct outcome:
the claim did not survive its own first real test, and it would not have
survived the first question in the room either.

The placement numbers do not rescue it. SEP's chi1/chi2 spread (48.8 / 27.6 deg)
is **comparable to or smaller than** ARG's in the same chain (54.0 / 89.6), so
the phosphate is not uniquely badly placed by torsion either. There is no
version of "rendered correctly but placed wrongly" that this dataset supports as
a phosphate-specific statement.

One incidental worth keeping: the peptide's PHE has chi1 SD of **0.70 deg**
across 20 samples at a mean of 173.0 deg -- the same rotamer every time -- while
ARG in the same chain swings 54-90 deg. The model is extremely confident about
some side chains in this peptide and not others, and that contrast is measured
on standard residues, so it is not a PTM artefact.

## Where the mechanism claim should come from instead

`RESULT_typing_four_arms.md`: a controlled intervention with a sham arm, on
geometry rather than on a variance ratio -- parent typing takes broken peptide
bonds from **22/60 to 1/60**, with a demonstrated safety condition (the wrong
parent costs 24/60 clashes). That is a defect, a fix, and a guard rail, and it
does not depend on any of the numbers retracted above.

Related external result to cite rather than re-derive: Jedryszek et al.,
*Probing and steering biology across Boltz-1's trunk-diffusion boundary*,
arXiv 2608.11475 (2026-08-11), report that geometry transfers across the
trunk->diffusion boundary while **sequence chemistry is strongly attenuated in
the diffusion module**, with linear probes, SAEs and causal interventions. That
is the mechanistic version of the sentence retracted here, already published, on
this exact model. They did not test PTMs, and they release their SAEs,
activations and code.
