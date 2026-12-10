# The 7CIQ/7CIR accuracy anomaly is the deposits disagreeing, not the model failing

2026-12-10. Opened as a loose end in `RESULT_crossmodel_miniesm.md`: under a
0.21 Å groove fit, Protenix mini_esm scored peptide CA RMSD 2.15-2.45 Å on 7CIQ
and 7CIR while the other six records sat at 0.45-0.78 Å. That gap is now
explained, and the explanation is not about Protenix.

## 1. What was ruled out first

| candidate | test | result |
|---|---|---|
| dangling terminus | per-residue CA deviation | **ruled out.** 96.5-99.5% of the squared deviation is in the middle of the peptide; the first two and last two residues contribute under 3% |
| peptide length | peptide length per record | **ruled out.** 7CIQ, 7CIR and 7DYN are all 10-mers; 7DYN scores 0.65-0.78 Å |
| peptide sequence | sequence comparison | **ruled out.** 7CIQ, 7CIR, 7DYN are all `RRFSRSPIRR` |
| different allele | heavy-chain sequence comparison | **ruled out.** 0 substitutions across 276 residues between all four |
| modification state | `RESULT_sasa.md` | **ruled out as the explanation.** 7CIR and 7DYN both carry SEP at P4 |

So 7CIR and 7DYN are the same 10-mer, phosphorylated at the same position, in
an identical heavy chain, and the same model scores 2.45 Å on one and 0.78 Å on
the other. Identical inputs cannot produce that. The deposits must differ.

## 2. They do, by more than the model's error

Deposit versus deposit, peptide CA RMSD, superposed on the same 180 α1/α2 CA
frame used everywhere else in this project:

| pair | n pep | RMSD | worst residue |
|---|---|---|---|
| 7CIQ / 7CIR | 10 | 1.84 Å | P7 4.67 Å |
| 7CIQ / 7CIS |  9 | 2.05 Å | P6 3.25 Å |
| **7CIQ / 7DYN** | 10 | **2.31 Å** | **P6 5.61 Å** |
| 7CIR / 7CIS |  9 | 2.97 Å | P7 5.19 Å |
| **7CIR / 7DYN** | 10 | **2.53 Å** | **P6 6.77 Å** |
| 7CIS / 7DYN |  9 | 2.72 Å | P6 4.03 Å |

Every pair agrees to 0.07-0.52 Å at P1-P4 and then diverges from P5 onward.
The disagreement is in exactly the region where the model's error sits.

**7CIR / 7DYN is the clean pair.** Same sequence, same allele, same
modification, two independent crystal structures -- 2.53 Å apart, with 6.77 Å
at P6. That is larger than the model's 2.45 Å error against 7CIR.

## 3. What this means

The central region of this 10-mer is **genuinely polymorphic across crystal
structures**. A prediction has to land on one conformer. Which deposit it is
scored against then decides whether it reads as 0.78 Å or 2.45 Å, and the
model's apparent accuracy on this family is mostly a statement about which
crystal form it happened to match.

So:

- **The anomaly is resolved, and it is not a Protenix defect.** Nothing was
  wrong with the gate, the frame, the numbering or the scoring.
- **Peptide RMSD against a single deposit is not a well-defined target for
  these records.** The inter-deposit spread (1.84-2.97 Å) is as large as the
  errors being reported. Any per-record peptide RMSD quoted for 7CIQ, 7CIR,
  7CIS or 7DYN needs this spread quoted beside it.
- **The good records may simply be the unique ones.** The 0.45-0.78 Å records
  are the EPR family, where we have four structures of `EPRSPSHSM`. Whether
  they agree with each other as well as the zhao family disagrees has not been
  checked, and it should be before "0.45-0.78 Å" is used as a baseline.

## 4. The part that needs attention before this goes in front of anyone

**P6 is where the deposits disagree most** -- 6.77 Å between 7CIR and 7DYN,
5.61 Å between 7CIQ and 7DYN -- and P6 burial is the observable the whole
phosphopeptide story is built on (`RESULT_sasa.md`, `RESULT_pred_sasa.md`,
`RESULT_epr_p6_burial.md`).

This does not refute the burial result, which is a SASA comparison and not a
coordinate RMSD, and which reproduces the crystal truths as a control. But a
6.77 Å coordinate disagreement at P6 between two structures of the same complex
means the crystal P6 position is not a single number for this family, and the
burial values derived from it inherit that. **The burial analysis needs to be
re-run per deposit, and the spread across deposits reported, before the P6
claim is presented as resting on a fixed crystallographic fact.**

Not yet done. No number in this report depends on it.

## 5. Reproduce

```
python3 -I scripts/deposit_disagreement.py
```

Per-residue model deviations came from the mini_esm arm, seed 1, sample 0,
using `protenix_score.py`'s own deposit loader and frame so the numbers line up
with the reported RMSDs.
