# Three-point conditioning beats the 200-sample floor

2026-12-12. Job 3671280 on `protenix_base_constraint_v0.5.0`, n=10 per arm.
Follows `RESULT_p4_floor_and_conditioning.md`, where one restraint moved the
restrained *distance* 2.14 Å but bought only 0.42 Å of real position.

## Result

7DYN P4 phosphate. Restraints are the crystal's three partners — Arg62 2.70 Å,
Glu63 4.47 Å, Glu163 4.49 Å. The sham carries **the same three pairs with every
demand shifted +4 Å**, so restraint count, atoms and presence are all held
constant and only the values differ.

| arm | Arg62 | Glu63 | **P4 position error** | peptide Cα |
|---|---:|---:|---:|---:|
| `g63_free` (none) | 3.12 | 8.06 | 2.72 ± 0.20 | 0.597 |
| `g63_pull` (1 restraint) | 2.84 | 5.92 | 2.30 ± 0.60 | 0.674 |
| **`g63_tri` (3 restraints)** | **2.56** | 7.05 | **1.82 ± 0.11** | **0.572** |
| `g63_tri_sham` (3, all +4 Å) | 2.83 | 7.33 | 2.40 ± 0.14 | 0.643 |
| *crystal* | *2.70* | *4.47* | *0* | — |

**Controlled content effect — `tri` vs matched `sham`: 0.58 Å** (≈10σ; pooled
se 0.056). Against free: **0.90 Å** (≈12σ). Restraint count and atoms are
identical between `tri` and `sham`, so neither presence nor count can explain it.

Three things matter here.

**1. It is cumulative and monotone.** 2.72 → 2.30 (one restraint) → **1.82**
(three). Geometric redundancy is what converts a satisfied distance into a
correct position, exactly as the one-restraint result predicted it would need to.

**2. It beats the Boltz-1 sampling floor.** `prune` at **n=200** gave median
2.46 Å, **0/200 below 1.5 Å**, and a best-of-200 of 1.978 Å. Three restraints
reach **1.82 Å as a mean at n=10**, with the tightest spread of any arm
(sd 0.11). Conditioning gets in ten samples what two hundred samples of
unconditioned decoding never reached.

**3. The pose improves rather than degrades.** peptide Cα 0.572 Å is the best of
all four arms, better than free (0.597). The restraint is not being satisfied by
wrecking the structure — the opposite.

Note the restraints are still **not satisfied**: Glu63 sits at 7.05 Å against a
demanded 3.97–4.97. Compliance is partial, yet the *combination* places the
phosphate better than any single satisfied distance did. The three pull in
different directions and the intersection is closer to the truth than any one.

## What this does and does not establish

**It does establish** that the model's phosphate error is not a capacity limit.
Given contact information it can place the phosphate roughly 0.9 Å better than
it ever does alone, and better than 200 unconditioned samples. The failure is in
the prior, not the architecture — consistent with
`RESULT_p4_two_dihedrals.md`, where the backbone and ester torsion are already
correct and the residual is one χ1 rotation.

**It does not establish a prediction method.** The restraints are *derived from
the crystal we are predicting*. This is not blind prediction and must never be
presented as one. Its honest uses are:
- a demonstration that the information is absorbable, which licenses work on
  better priors for modified residues;
- a practical tool where partial experimental restraints exist — crosslinks,
  mutagenesis, NMR — which is a real use case, not a consolation.

The prospective version needs contacts predicted rather than read off the
answer, and that has not been attempted.

## Not claimed

- One record, one peptide, n=10 per arm, one checkpoint.
- Protenix-vs-Boltz comparisons here are across **different models**; the
  1.82 Å vs 2.46 Å contrast shows conditioning beats unconditioned sampling, not
  that Protenix beats Boltz-1.
- Not independently audited. The auditor assigned to the dihedral work was
  killed by a usage limit mid-run and has not been resumed.
