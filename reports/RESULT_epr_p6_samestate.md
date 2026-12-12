# BANNER 2026-12-12 — THE 0.258 SPREAD STANDS; THE CONCLUSION DOES NOT FOLLOW

**"Control spread 0.258 against a claimed gap of 0.251 — withdraw it" (:96-97)
no longer follows from its own inputs.** That 0.251 comparator is built on the
superseded 7DYN 0.043 and the **withdrawn, register-shifted** 7CIS 0.285
(`RESULT_epr_p6_burial.md:14`, `RESULT_p6_per_deposit.md:33`). On the convention
this project rules authoritative (`RESULT_sasa.md:147`) and with 7CIS removed,
the corrected cross-state gap is **0.427** (`RESULT_p6_per_deposit.md:50`).

0.427 is **larger** than the 0.258 same-state control, so the argument as
written — that the control swamps the effect — is inverted by the corrected
numbers. **This does not revive the burial claim:** the corrected gap rests on
**n=1 exposed structure**, which is weaker evidence than the original n=2, and
the magnitude figures are separately void on the self-occlusion convention. The
honest position is that the comparison is currently **undetermined**, not that
it was refuted.

**What stands unchanged:** the same-state spread itself, **0.258 across five
SER-at-P6 EPR deposits**. That measurement is independent of the Zhao
comparator and of both conventions. It is the part of this file to quote.
Full conflict map: `INDEX_CONFLICTS.md` (b)3.

---

# The same-state P6 control, from the EPR family: geometry separates, burial does not

2026-12-10. `RESULT_p6_per_deposit.md` could only get **n=1** same-state pair out
of the zhao family, which is not a control. The EPR family supplies a real one
and it is inference-free — every structure was already on disk.

## 1. Why this family is the right control

Seven validation records of the peptide `EPRSPSHSM` (MLL cleavage product N320),
all HLA-B\*07, **heavy chain fully sequence-identical across all seven** (275
residues), b2m 100, exactly three protein entities, no TCR
(`RESULT_epr_family.md`). The chemistry varies at **P4**, across four
chemistries — SER, SEP, E7P, OSE.

So **P6 carries an unmodified serine in every one of them.** Every pair is a
same-state pair at P6. That is exactly the comparison the zhao family cannot
make.

Five are usable. 7S79 and 7S7D are excluded because `pser_sasa.py` finds HIS at
their position 6, i.e. their residue numbering is offset and a position-6
comparison would not be a register match.

## 2. P6 burial across five same-state, well-determined deposits

| record | cluster | P6 residue | burial | B/meanB |
|---|---|---|---|---|
| 7RZD | A | SER | 0.821 | 1.46 |
| 7RZJ | A | SER | 0.822 | 1.32 |
| 7S8F | B | SER | 0.698 | 1.41 |
| 7S8E | B | SER | 0.660 | 1.25 |
| 7S8A | B | SER | 0.563 | 1.16 |

**Same-state burial spread = 0.821 − 0.563 = 0.258.**

Every one of these is well determined: B/meanB 1.16–1.46, all under 1.5. Contrast
the zhao family, where both "exposed" records sit at 2.05 and 2.71 and the
report had to warn against quoting them to three decimals.

### This is the number that kills the burial claim

| quantity | value |
|---|---|
| zhao cross-state P6 burial gap — **the claim** | **0.251** |
| EPR same-state P6 burial spread — **the control** | **0.258** |

**The crystal-to-crystal burial spread among five same-chemistry,
well-determined deposits is slightly larger than the entire buried-versus-exposed
gap the topic-3 crystal claim rests on.** Burial at P6 does not separate
chemistry from crystal choice. That is not a caveat to attach; it means the
burial framing has to go.

Note also *where* the variation sits: within cluster A the two burials are 0.821
and 0.822 — a spread of **0.001**. Within B, 0.563–0.698. So P6 burial is highly
reproducible *inside* a conformational cluster and varies *between* clusters —
and cluster membership is **not** chemistry (A holds SER and SEP; so does B).
**P6 burial is a property of which conformer the crystal landed in, and
chemistry does not pick the conformer.**

## 3. P6 CA geometry, same five deposits, all ten pairs

| pair | clusters | pep RMSD | P6 dev | worst position |
|---|---|---|---|---|
| 7RZD/7RZJ | A/A | 0.08 | 0.10 | P4 |
| 7S8E/7S8F | B/B | 0.07 | 0.14 | P6 |
| 7S8A/7S8E | B/B | 0.29 | 0.28 | P4 |
| 7S8A/7S8F | B/B | 0.29 | 0.36 | P7 |
| 7RZD/7S8F | A/B | 0.74 | **2.15** | **P6** |
| 7RZD/7S8E | A/B | 0.79 | **2.28** | **P6** |
| 7RZD/7S8A | A/B | 0.85 | **2.38** | **P6** |
| 7RZJ/7S8F | A/B | 0.76 | **2.23** | **P6** |
| 7RZJ/7S8E | A/B | 0.81 | **2.36** | **P6** |
| 7RZJ/7S8A | A/B | 0.87 | **2.45** | **P6** |

| | n pairs | P6 CA deviation |
|---|---|---|
| within a conformational cluster | 4 | 0.10 – 0.36 Å |
| across clusters, **same chemistry** | 6 | **2.15 – 2.45 Å** |

With chemistry held fixed, P6 still moves up to **2.45 Å**, and **P6 is the
maximum-displacement position in all six cross-cluster pairs.** So "P6 is the
residue that moves" is, by itself, not evidence of chemistry at all.

## 4. But the geometry claim survives, with a real margin

| comparison | P6 CA deviation |
|---|---|
| zhao **cross-state** (10-mers, P6 SER vs P6 SEP) | **5.61 – 6.77 Å** |
| EPR **same-state** (chemistry fixed, worst case) | **2.45 Å** |

**The cross-state displacement is 2.3–2.8× the largest same-state crystal
variation**, measured on n=6 same-state pairs rather than n=1, with
well-determined B-factors throughout.

So the two halves of the crystal argument come apart:

- **Burial at P6: does not separate.** Control spread 0.258 against a claimed
  gap of 0.251. Withdraw it.
- **CA displacement at P6: separates, by about 2.5×.** Keep it, and quote the
  same-state control beside it.

That is a narrower claim than the one the project has been making, and it is the
first version of it that has a control.

## 5. What to say

The defensible crystal-side statement is about **position, not exposure**:
phosphorylating P6 displaces its Cα by 5.6–6.8 Å, against a same-chemistry
crystal-to-crystal ceiling of 2.45 Å from five independent deposits of a
different peptide in a different allele. It is not "the crystal says buried and
the model says exposed" — the burial numbers do not support a buried/exposed
dichotomy once the control is in hand.

The **model-side** claim is untouched by any of this and does not depend on the
crystals agreeing: the model emits one default P6 conformer regardless of the
chemistry declared in its input. `RESULT_epr_family.md` §3 makes the same point
inside this family and more strongly — the deposited structures split A/B, the
model predicts **A for all seven**, and the input differs only in chemistry
across four chemistries. **That is the claim to lead on.**

## 6. Reproduce

```
python3 -I scripts/pser_sasa.py --records epr     # burial, 5 usable records
python3 -I scripts/epr_p6_samestate.py            # all ten pairwise P6 deviations
```
