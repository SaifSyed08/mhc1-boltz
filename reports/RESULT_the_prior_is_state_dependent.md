# The contact a knowledge-based restraint would name is a singleton — but the contact it SHOULD name is conserved

> **TITLE AND CAUSAL CLAIM CORRECTED 2026-12-12** after an independent audit
> supplied a fourth deposit I had omitted. The original title was
> *"...is itself phosphorylation-dependent"* and the original claim was that
> phosphorylating P6 moves the P4 phosphate 3.42 Å. **7CIS refutes the
> attribution**: it is di-phosphorylated exactly like 7DYN and still has no
> Arg62 NH1 contact (P–NH1 **6.187 Å**). With one record per cell, "has the
> NH1 bidentate" correlates with nothing but *being 7DYN*. The negative
> conclusion is **stronger** than I wrote; the mechanism is withdrawn.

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
| **7DYN P4** (10-mer, di-phospho) | Arg62 NH1–O3P **2.698**, NH1–O2P 2.992, CD–O2P 2.987, NE–O2P 3.783, CZ–O2P 3.796, CG–O2P 3.891 | **3.334 Å** |
| **7CIR P4** (10-mer, mono-phospho) | Arg62 **NH2**–O1P 3.559 — *and nothing else* | **6.753 Å** |
| **7CIS P4** (**9-mer, di-phospho**) | Arg62 **NH2**–O2P 2.817, CZ–O2P 3.878 | **6.187 Å** |
| 7DYN P6 | none | 9.108 Å |

**The Arg62 NH1 bidentate exists in exactly one of the three phosphorylated
deposits.** 7CIR lacks it (6.753 Å) and so does 7CIS (6.187 Å) — and 7CIS
carries SEP at both 4 and 6, the same chemical state as 7DYN. So the contact
does not track phosphorylation state.

**I cannot say what does.** The design is one record per cell: 7DYN is a 10-mer
di-phospho, 7CIR a 10-mer mono-phospho, 7CIS a **9-mer** di-phospho. P6 state,
peptide length and plain crystal-to-crystal variation are mutually
inseparable, and the single variable that predicts the bidentate is *being
7DYN*. My original sentence — "the records differ only in whether position 6 is
phosphorylated, and that moves the phosphorus 3.42 Å" — is **withdrawn**.

This is *consistent with* this project's notes on Zhao et al. (Arg62 contacts
the P4 phosphosite in the di-phosphorylated form). **I have not read the paper
— the full text is paywalled — and 7CIS, also di-phosphorylated, does not show
the contact, so the published statement is probably narrower than the notes
record.** An earlier version of this file claimed to "independently reproduce"
their finding; that was wrong twice over, because the notes are the thing under
test rather than a second source, and because 7CIS contradicts the
generalisation as the notes state it.

## What this costs the earlier framing

Three corrections, in increasing order of how much they matter.

1. **"A general rule" is wrong, and worse than I said.** "The P4 phosphate
   contacts Arg62 **NH1** at salt-bridge distance" is true of 7DYN and false of
   **both** siblings, by 3.4 Å and 2.9 Å. It is a singleton, 1 of 3. A
   restraint built on it is wrong for two thirds of the available deposits.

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
