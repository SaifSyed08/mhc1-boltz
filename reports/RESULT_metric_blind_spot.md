# The default peptide metric is blind to exactly the atoms the project is studying

Computed 2026-12-08 on the backup machine. Two findings, one of which corrects a
conclusion recorded earlier the same day.

## 0. Summary

1. **"Putting the modified residues back changes the median by 0.000 A, so the
   exclusion is cosmetic" is true for the aggregate over 99 records and false
   for every record the phosphorylation question lives in.** 86 of 99
   validation records carry no modified residue at all, so on 87% of the set
   the two metrics are *identical by construction*. On the two records with two
   modified residues the default metric understates peptide error by a median
   of **+0.17 to +0.22 A**, and on 7CIS alone by **+0.31 to +0.35 A** in three
   of four checkpoints.
2. **7CIS is not a truncated 10-mer. It is a genuine 9-mer**, a different
   peptide from its three family twins. The project has been treating 7CIQ /
   7CIR / 7DYN / 7CIS as a four-point chemistry series at fixed length. It is
   not one.

Neither finding needed new compute. Both were in data already on disk.

## 1. How the default metric loses the phosphoresidues

`pep_rmsd` in `val_peptide_rank*.jsonl` selects peptide CA atoms through Boltz's
own frame machinery. Modified residues (SEP, TPO, PTR, E7P, OSE) are tokenized
per atom and contribute **no CA token** (`featurizer.py:748` / `:773`), and
`atom_center` points at **N** rather than CA for SEP. So the default metric
silently drops one CA per modified residue.

`src/peptide_rmsd.py` already carries the fix: `pep_rmsd_all` selects CA by atom
**name**, which is the only route that works. It has been logged on five evals
and was not being used.

The two metrics on the phosphopeptide family, matched-depth runs
(`max_seqs=1`, pocket conditioning off), mean over 3 diffusion samples:

| run | record | CA used by default | CA by name | dropped | `pep_rmsd` | `pep_rmsd_all` | delta |
|---|---|---|---|---|---|---|---|
| pre_mr | 7CIQ | 10 | 10 | 0 | 1.666 | 1.666 | +0.000 |
| pre_mr | 7CIR | 9 | 10 | 1 | 2.482 | 2.369 | -0.113 |
| pre_mr | **7CIS** | **7** | **9** | **2** | **0.562** | **0.910** | **+0.349** |
| pre_mr | 7DYN | 8 | 10 | 2 | 1.366 | 1.365 | -0.001 |
| abrupt_mr | 7CIQ | 10 | 10 | 0 | 2.197 | 2.197 | +0.000 |
| abrupt_mr | 7CIR | 9 | 10 | 1 | 2.257 | 2.149 | -0.108 |
| abrupt_mr | **7CIS** | **7** | **9** | **2** | **0.438** | **0.749** | **+0.311** |
| abrupt_mr | 7DYN | 8 | 10 | 2 | 0.595 | 0.620 | +0.025 |
| taper_mr | **7CIS** | **7** | **9** | **2** | **0.413** | **0.763** | **+0.350** |
| taper_mr | 7DYN | 8 | 10 | 2 | 0.565 | 0.657 | +0.092 |

**7CIS's headline score is computed over seven of its nine CA atoms, and the two
it omits are both phosphoserines.** Putting them back moves it from 0.41-0.56 A
to 0.75-0.91 A, a 56-85% increase.

## 2. Why the aggregate hid it

Delta (`pep_rmsd_all` minus `pep_rmsd`), all 99 records, grouped by how many CA
atoms the default metric drops:

| run | dropped 0 | dropped 1 | dropped 2 | all 99 |
|---|---|---|---|---|
| pre_mr | n=86, median +0.000 | n=11, median -0.002 | n=2, median **+0.174** | median +0.000 |
| abrupt_mr | n=86, median +0.000 | n=11, median -0.012 | n=2, median **+0.168** | median +0.000 |
| taper_mr | n=86, median +0.000 | n=11, median -0.011 | n=2, median **+0.221** | median +0.000 |
| b9_mr (60 rec) | n=52, median +0.000 | n=6, median +0.002 | n=2, median +0.015 | median +0.000 |

The all-99 median is **exactly** +0.000 because 86 of 99 records have a delta of
exactly zero. That is not evidence that the exclusion does not matter. It is
evidence that 87% of the set has no modified residue, which was never in
question.

**The exclusion is perfectly correlated with the independent variable.** A
record has a non-zero delta if and only if its peptide carries a modified
residue, which is exactly the condition the phosphorylation hypothesis is about.
Aggregating over a set that is 87% controls and reading the aggregate as
"cosmetic" is the error.

`b9_mr` dissents on 7CIS (+0.014 rather than +0.31). It is also a partial run
(60 of 99 records), so this is recorded as a checkpoint-dependent magnitude
rather than a contradiction: three of four checkpoints agree at +0.31 to +0.35,
one does not.

### Consequence

Any claim about phosphorylation must quote `pep_rmsd_all`. In particular
`reports/RESULT_phosphate_placement.md`'s section 1b, which concluded the
exclusion is "cosmetic, not a defect", is **correct about the 99-record median
and wrong as a licence to keep using `pep_rmsd` on the phospho family**. The
conclusion is amended there rather than withdrawn: the median statement stands,
the licence does not.

## 3. 7CIS is a 9-mer, not a shortened 10-mer

From `data/rcsb_meta.json`, the deposited polymer **entity** sequences --
not the modelled chains, so disorder cannot explain a difference:

| record | entity 3 sequence | entity description | length | resolution |
|---|---|---|---|---|
| 7CIQ | `RRFSRSPIRR` | ARG-ARG-PHE-**SER**-ARG-**SER**-PRO-ILE-ARG-ARG | 10 | 1.59 A |
| 7CIR | `RRFSRSPIRR` | ARG-ARG-PHE-**SEP**-ARG-**SER**-PRO-ILE-ARG-ARG | 10 | 1.81 A |
| 7DYN | `RRFSRSPIRR` | ARG-ARG-PHE-**SEP**-ARG-**SEP**-PRO-ILE-ARG-ARG | 10 | 2.00 A |
| 7CIS | `RRFSRSPIR` | ARG-ARG-PHE-**SEP**-ARG-**SEP**-PRO-ILE-ARG | **9** | 2.10 A |

7CIS's crystallized peptide is nine residues. The C-terminal arginine is **not
in the entity at all**, so this is not an unmodelled terminus -- it is a
different ligand.

This answers the open question of why 7CIS clusters apart from its twins
(`reports/RESULT_epr_family.md`, `RESULT_phosphate_placement.md`). It clusters
apart because **it is a 9-mer in a class I groove and they are 10-mers**, which
is a different binding mode, not a different chemistry response. Across the
validation set the length split is 74 nonamers, 15 decamers, and 10 others, so
nonamers are also the easier and far better represented class.

### What the family actually is

Not a four-point chemistry series. Two clean two-point comparisons:

| comparison | holds fixed | varies | records |
|---|---|---|---|
| chemistry at fixed length | 10-mer `RRFSRSPIRR` | SER vs SEP at P4 | 7CIQ vs 7CIR |
| length at fixed chemistry | bis-phospho at P4 and P6 | 10-mer vs 9-mer | 7DYN vs 7CIS |

That is a better design than the one the project has been using, and it was
available the whole time. It also means **7CIS carries no information about the
chemistry response at all** -- it differs from every 10-mer in the family by
length as well as by chemistry, so any 7CIS-vs-twin difference is confounded.

## 4. What this does to earlier claims

| claim | where | status |
|---|---|---|
| "Putting modified residues back changes the median by 0.000 A, so the exclusion is cosmetic" | `RESULT_phosphate_placement.md` s1b | **AMENDED.** True of the 99-record median; false as a licence. On the 2 records with 2 modified residues the delta is +0.17 to +0.22 A median. |
| "Severe phosphate misplacement does not generalise beyond RRFSRSPIRR" | `RESULT_epr_family.md` | **WEAKENED.** It rested partly on 7CIS scoring well, and 7CIS's score rises 56-85% once its phosphoserines are counted. |
| 7CIS clusters apart from its twins; cause unknown | `RESULT_epr_family.md`, `RESULT_phosphate_placement.md` | **RESOLVED.** It is a 9-mer. Not a chemistry effect. |
| Within-family ranking of 7CIQ / 7CIR / 7CIS / 7DYN by `pep_rmsd` | several | **NOT COMPARABLE.** 10, 9, 7 and 8 atoms respectively. Use `pep_rmsd_all` (10, 10, 9, 10), and even then 7CIS is a different-length ligand. |

## 5. Standing check this motivates

`scripts/claim_checks.py` holds three checks against the error class behind the
deposited-floor retraction. This is a fourth, of a different class, and it is
not yet mechanised:

> **An aggregate over a set that is mostly controls does not license a statement
> about the treated subgroup.** Before reading an aggregate as "no effect",
> report n and the effect size for the subgroup the hypothesis is about.

Here: 86 of 99 records could not possibly show the effect, and the two that
could showed it at +0.17 to +0.22 A.

## 6. Reproduction

```
scp scripts/... ; ssh ls6
cd $WORK/mhc1-boltz && python3 -I /tmp/mod_ca_audit.py
```

reads `runs/eval_val99/{pre_mr,abrupt_mr,taper_mr,b9_mr}/val_peptide_rank*.jsonl`
and `data/rcsb_meta.json`. Both are on LS6; the eval rows are the same ones every
other report in this directory uses.
