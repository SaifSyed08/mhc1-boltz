# P4 chemistry does not move the P4 backbone — seven crystals, four chemistries

2026-12-12. **Zero GPU, crystals only.** No predictions, no superposition, no
model. φ is an internal coordinate.

Context: `RESULT_p4_backbone_dihedrals.md` found Boltz-1 (`prune`) mis-predicts
7DYN's P4 φ by **+23.9°** (unimodal, R=0.98), against a median error of 7.7° at
the unmodified positions of the same peptide. That shows the error is large for
that peptide. It does not say whether 24° is large *for this position* — if P4's
backbone genuinely swings when the residue is phosphorylated, a model moving it
would be modelling something real.

The EPR set answers this directly: **one scaffold** (`EPRSPSHSM`, HLA-B*07),
**seven deposits**, with P4 chemistry varying across **four** species.

## Result

| pdb | P4 | φ | ψ |
|---|---|---:|---:|
| 7RZD | SER | −58.3 | 148.0 |
| 7S8F | SER | −65.7 | 145.3 |
| 7RZJ | SEP | −66.6 | 153.4 |
| 7S8A | SEP | −69.1 | 147.0 |
| 7S8E | SEP | −60.2 | 142.7 |
| 7S79 | E7P | −70.6 | 148.8 |
| 7S7D | OSE | −58.4 | 152.5 |

**Circular mean −64.1°, Mardia sd 4.7°, R = 0.997, total spread 12.3°.**

**The chemistries interleave completely.** SER spans −58.3 to −65.7; SEP spans
−60.2 to −69.1, inside the SER range. E7P (−70.6) and OSE (−58.4) sit at the two
ends without separating. There is no phospho-vs-unphospho split in φ at all.

## What this establishes

**Phosphorylation does not reposition the P4 backbone in real structures.** The
backbone at that position is held to within ~5° whatever is attached to it.

So the model's **+23.9° φ error at 7DYN's P4 is not a real effect being
captured** — it is an error nature does not make. That strengthens the backbone
finding: the largest single contributor to the misplaced phosphate (~1.59 Å of
2.56) is a backbone deviation with no counterpart in the crystals, across four
chemistries.

## The caveat that bounds it

**7DYN's P4 φ is −131.2°, about 67° away from this cluster.** Different peptide
(`RRFSRSPIRR`), different allele. So φ at P4 is **scaffold-determined, not
position-universal**, and the 4.7° spread measured here does **not** bound what
7DYN's φ may be. What transfers is the *conditional* statement — within a fixed
scaffold, P4 chemistry does not move φ — not an absolute window.

Testing the model claim properly needs predictions for these seven records with
the φ error measured per record. Those do not exist: the EPR work went through
the hydra eval path, which dumps coordinates without atom names, so φ cannot be
computed from it without a geometric atom mapping. That mapping is the obvious
next step and is deliberately not attempted here.

## Not claimed

- One scaffold and one allele. Seven deposits, but **not seven independent
  backbones** — they are the same peptide in the same groove, so this measures
  the reproducibility of a conformation, not its range across biology.
- ψ is reported for completeness and is similarly tight (142.7–153.4) but was
  not the subject.
- No model number appears in this file except the 7DYN φ error quoted from
  `RESULT_p4_backbone_dihedrals.md`, which is n=1 record and un-audited.
- Resolution and B-factors are not weighted; a poorly determined φ counts the
  same as a well determined one.

## Method note

The peptide is selected as **the shortest amino-acid polymer of ≥ 8 residues**,
not the shortest chain. A first pass used shortest-chain and returned a
two-residue "peptide" for 7RZJ, dropping that record — the trap already recorded
in `scripts/score_restraint.py`'s own docstring. 7RZJ is SEP at P4 and is
included above.
