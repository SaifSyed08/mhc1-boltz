# Can a physics-style criterion recognise the experimental pose? Two tried, both negative

Addresses the untested half of topic-3 question 4. `RESULT_reranker_ceiling.md`
bounds what a rescorer can *buy* (0.110 A median oracle gain over existing
samples; ~0 for the phospho family, since the right conformer is never
sampled). This asks the prior question: put the crystal in front of a scorer
alongside the predictions - can it tell which one is real?

GPU-free. `scripts/phosphate_contacts.py`, run on the dumped Zhao-family
coordinates. Truth and predictions come from the SAME dump through the SAME
code, so a difference cannot be two readers disagreeing.

## Criterion 1: steric clash — FAILED ITS OWN CONTROL

Peptide-MHC heavy-atom pairs under 2.2 A. Initially striking: the crystal has
**zero** clashes in every record while 17 of 18 predicted poses have at least
one. Then the control killed it. Unmodified **7CIQ**, which has no phosphate at
all, clashes just as much - samples at 12/1/6 (pretrained) and 2/6/16
(fine-tune) against a zero-clash crystal.

So "crystals do not clash and diffusion samples do" is a generic property of
the generative model, not anything about phosphorylation. **Claim withdrawn
before it was reported.** It would separate the crystal from predictions
perfectly and tell us nothing.

## Criterion 2: phosphate–basic-nitrogen contacts — UNINFORMATIVE

Contacts within 4.0 A between peptide phosphate/phosphonate/sulfate oxygens and
groove ARG NE/NH1/NH2, LYS NZ, HIS ND1/NE2. A phosphate buried in an
arginine-lined groove should make salt bridges; one in solvent should not.

| checkpoint | record | crystal | three samples | crystal rank of 4 |
|---|---|---|---|---|
| pretrained | 7CIR | 1 | 2, 1, 2 | 3rd |
| pretrained | 7DYN | 3 | 1, 3, 2 | **1st** |
| pretrained | 7CIS | 1 | 0, 2, 2 | 3rd |
| fine-tune | 7CIR | 1 | 2, 0, 0 | 2nd |
| fine-tune | 7DYN | 3 | 2, 3, 2 | **1st** |
| fine-tune | 7CIS | 1 | 5, 4, 6 | **4th** |

**A scorer maximising this picks the crystal 2 times in 6. Chance is 1.5 in 6.**
It is not better than guessing. The worst case runs the wrong way hard: on 7CIS
the fine-tune's samples make 4-6 phosphate-basic contacts against the crystal's
1, so a contact-maximising rescorer would rank all three predictions above the
experimental structure.

## What this does and does not license

**Does:** two cheap, interpretable criteria fail to identify the experimental
pose, and one of them is actively anti-correlated. Together with the 0.110 A
oracle ceiling, that is two independent reasons rescoring is unpromising here -
a rescorer cannot buy much, and these criteria cannot tell what to buy.

**Does not:** neither is a force field. Contact counting has no desolvation
term, and burying a charged phosphate carries a large desolvation penalty that a
real energy function would include and this does not. **This is not evidence
that physics-based scoring fails** - it is evidence that two naive proxies do.

**The blocker on doing it properly, stated honestly.** A real MM-GBSA or
implicit-solvent energy needs parameters for phosphoserine, which is a
non-standard residue absent from the default protein force fields. Obtaining or
deriving SEP/E7P/OSE parameters is the real work, and it is not an afternoon.
Until that is done, question 4 has a ceiling (answered) and a recognition test
(two negative proxies, no definitive answer).
