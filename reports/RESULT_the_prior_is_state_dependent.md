# The contact a knowledge-based restraint would use is itself phosphorylation-dependent

2026-12-12. Zero GPU — measured from the deposits with
`scripts/score_restraint_v2.py`'s reader. **This weakens a framing I wrote
earlier today** in `RESULT_phosphate_is_controllable.md`, and it is a finding
in its own right.

## What I checked and why

That report ends by proposing the experiment that would turn a controllability
result into a method: supply the restraint from **prior knowledge** instead of
from the crystal. The knowledge chosen was Zhao et al., *iScience*
2022;25(4):104013 — the deposition paper for this family — which reports that
**Arg62 contacts the P4 phosphosite**. The demand was set at an ideal-geometry
salt-bridge distance (3.8–4.3 Å on the phosphorus), not at a measured one.

Before generalising that recipe to a second record, I measured whether the
contact it names exists in the other members of the same family.

## It does not

All heavy-atom contacts under 4.0 Å between the P4 phosphate
(P/O1P/O2P/O3P) and the groove, side chains only:

| deposit, site | contacts < 4 Å | P — Arg62 NH1 |
|---|---|---|
| **7DYN P4** (di-phospho) | Arg62 NH1–O3P **2.698**, NH1–O2P 2.992, NE–O2P 3.783, CZ–O2P 3.796, CG–O2P 3.891, CD–O2P 2.987 | **3.334 Å** |
| **7CIR P4** (mono-phospho) | Arg62 **NH2**–O1P 3.559 — *and nothing else* | **6.753 Å** |
| 7DYN P6 | none | 9.108 Å |

Same peptide, `RRFSRSPIRR`. Same groove, same allele. The two records differ
only in **whether position 6 is also phosphorylated** — and that moves the P4
phosphorus **3.42 Å** relative to Arg62 NH1, from a bidentate salt bridge to no
contact at all.

**This independently reproduces Zhao et al.'s own finding**, which this
project's notes record as: *P6 phosphorylation changes how the P4 phosphosite
binds; Arg62 contacts the P4 phosphosite only in Dip-RR10.* Dip-RR10 is 7DYN.
I measured it from the coordinates without having read their figure, and the
direction and the specificity both match.

## What this costs the earlier framing

Three corrections, in increasing order of how much they matter.

1. **"A general rule" is wrong.** "The P4 phosphate contacts Arg62 at
   salt-bridge distance" cannot be written as a rule for this family: it is
   true of 7DYN and false of 7CIR by 3.4 Å. A restraint scheme built on it
   would be actively wrong for the mono-phosphorylated member.

2. **The prior is less answer-independent than I implied.** Zhao et al. report
   the Arg62–P4 contact *for the di-phosphorylated form specifically*, which is
   the form the running arm predicts. So `g63_prior` supplies **published,
   structure-specific** knowledge at a **textbook** distance — materially
   weaker than a general rule, though still meaningfully different from feeding
   this crystal's measured 3.334 Å. The honest label is *published contact,
   generic distance*, not *prospective*. The report and
   `scripts/build_restraint_input.py` both say "prospective" and both need that
   word replaced.

3. **The running arm is still worth its GPU**, because it answers a narrower
   but real question: does the channel need the *measured* distance, or does a
   textbook distance on a *correctly named* pair suffice? The demand is +0.47 Å
   long against the truth, so it tests tolerance to an imperfect number. It
   simply cannot be presented as evidence that the method transfers.

## The finding, stated positively

**Any knowledge-based restraint for a phosphosite inherits the problem it is
trying to solve.** The groove contact to restrain *to* depends on the
phosphorylation state of a *different* residue two positions away — which is
precisely the state-dependence the model is being asked to predict. So a prior
cannot be read off the unmodified structure, nor off a homolog in a different
state, without risking a 3.4 Å error in the demand itself.

That is a genuine obstacle to the whole class of prior-knowledge restraint
schemes, and it is the kind of thing the deposits can establish without any
model. It also explains why the oracle restraint is a clean upper bound and why
closing the gap to a method is harder than it looks.

## What would actually be prospective

Not attempted here; recorded so it is not confused with what was.

- **Restrain to the nearest basic nitrogen in the model's own unrestrained
  prediction**, rather than to a named residue. Uses no deposit at any step.
  Risk: the unrestrained prediction puts the phosphate 2.7 Å wrong, so its
  "nearest arginine" may be the wrong one — testable by checking, across the
  family, whether the nearest-Arg identity in the free prediction matches the
  deposit's.
- **Restrain the phosphate to the groove's conserved basic cluster as a set**
  (be within salt-bridge distance of *any* of Arg62/Arg65/Lys66/Arg97/Arg156,
  whichever the allele carries) rather than to one named partner. A set-valued
  demand is weaker but state-independent, and it is what the chemistry actually
  licenses.
- Either needs the restraint vocabulary to express "any of", which the Protenix
  contact schema may not support — check before designing around it.

## Reproduce

```
.venv/bin/python -I -c "..."   # see this session's command, or:
.venv/bin/python -I scripts/score_restraint_v2.py \
    --root ~/work/ls6-pull/protenix_v2 --crystal ~/work/structures/7cir.cif --pos 4
```
(the second form prints 7CIR's own restrained-pair distances in its header)
