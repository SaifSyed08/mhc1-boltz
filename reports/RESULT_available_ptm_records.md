# What modified residues we actually have: 35 codes across 1,084 pMHC deposits

Every cross-engine claim in this project currently rests on **5 modified records**, and the weakest joint in the strongest claim is a 2-helped-2-hurt split (`RESULT_mol1_responds_but_not_correctly.md`). This is the inventory that fixes it, and the data is already on disk — no new GPU, no new downloads.

Scanned all 1,084 preprocessed deposits in `data/processed/structures`, taking residues with `is_standard == False` that sit **inside a protein polymer chain** (`mol_type == 0`), which excludes the solvent and cryoprotectant noise that dominates a naive scan (GOL in 256 records, EDO in 113, SO4 in 132).

## Genuine post-translational modifications

| code | records | what it is |
| --- | ---: | --- |
| **SEP** | **18** | phosphoserine — the family we have been using |
| **CSO** | **6** | S-hydroxycysteine (oxidised Cys) |
| **FME** | **6** | N-formylmethionine |
| **CIR** | **5** | **citrulline** — the rheumatoid-arthritis autoantigen |
| NIY | 1 | 3-nitrotyrosine |
| PCA | 1 | pyroglutamate |
| MYR | 3 | myristoylated |
| ACE | 1 | N-acetyl |

**SEP 18, CSO 6, FME 6, CIR 5 = 35 records with a real PTM**, against the 5 currently in the cross-engine test. A 7× expansion from data in hand.

`CIR` matters more than its count suggests. The census cites citrulline as a motivating example of a non-obscure unnamed modification; we have five deposits of it and have never run one. It is also chemically **opposite** to phosphorylation — citrullination *removes* a positive charge from arginine, where phosphorylation *adds* negative charge. An engine that responds to phosphate because it has learned "phosphate near Arg65/Lys66" should behave differently on a modification that deletes a charge. That is a far stronger test than more phosphoserines, which only enlarge n.

## Unnatural and synthetic residues, listed separately on purpose

ABA (8), PRQ (6), MAA (5), 3AZ (4), PRV (4), BAL/GIC/TIG/XY1/QM8 (2 each), and singles: CDE, ESC, PRW, PFF, F2F, ACE, TYI, XFW, GRN, NVA, LPH, NLE, KYN, QCN, QMB, DPN, E7P, OSE.

These are **not** PTMs — they are designed or unnatural amino acids from peptide-engineering studies. They are useful for a different question (does the model handle *any* non-standard residue) and must not be pooled into a PTM claim. Keeping them separate is the point of listing them.

## Why this changes the plan

The next cross-engine run should use **SEP 18 + CIR 5** rather than 5 records of one chemistry. That gives:

1. **A rate instead of a direction.** 18 phosphoserine records can support "no net accuracy benefit" as a measured quantity with an interval, which 5 cannot.
2. **A second, charge-opposite chemistry.** If Mol-1's response is real chemistry rather than pattern-matching a phosphate group, citrulline should behave differently and predictably.
3. **A test of the anchor envelope on more sequences**, addressing the n=1-sequence-per-cell limit in `RESULT_typing_four_arms.md`.

## One caution

`is_standard == False` inside a protein chain is a *structural* flag from preprocessing, not a curated PTM annotation. Codes were classified above by hand against the CCD. Before running, each record should be checked for whether the modified residue is in the **peptide** chain or the **heavy chain** — a modification on the MHC itself is a different experiment, and the counts here do not distinguish them.
