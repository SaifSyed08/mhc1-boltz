# The EPR family's unexplained A/B split is a P6 burial split — and P4 chemistry does not cause it

Crystals only, computed 2026-12-09 on the backup machine with `scripts/pser_sasa.py`
(extended this session with `--records` and auth-chain resolution). Burial =
1 − SASA(residue, in complex) / SASA(residue, peptide alone), Lee–Richards,
probe 1.4 Å, shared SER/SEP atom set, heavy chain + b2m. Identical method and
atom set to `RESULT_sasa.md`, so these numbers are comparable to the Zhao table.

Regression check: the Zhao four reproduce 0.536 / 0.944 / 0.043 / 0.285 exactly
on this script's convention. **Quote 0.109 for 7DYN, not 0.043**
(`RESULT_sasa.md:105-155`): `pser_sasa.py:182` drops SEP's own phosphate atoms
from the system, `pred_sasa.py:114` keeps them as occluders over OG. The
regression check is still a valid regression check; the number it reproduces is
just not the one to publish. 7CIS's 0.285 is withdrawn separately -- it is
register-shifted by +1 from index 6 on. (Both corrected 2026-12-11.)

## P6 burial, all seven EPR records

Scaffold `EPRSPSHSM`, one groove, 275 heavy-chain residues identical
position-by-position. P6 is SER in **all seven** — the chemistry is at P4.

| record | P4 chemistry | cluster (`RESULT_epr_family.md` §4) | P6 burial |
|---|---|---|---|
| 7RZD | SER | A | 0.821 |
| 7RZJ | SEP | A | 0.822 |
| 7S79 | E7P | A | 0.813 |
| 7S7D | OSE | A | 0.809 |
| 7S8F | SER | B | 0.698 |
| 7S8E | SEP | B | 0.660 |
| 7S8A | SEP | B | 0.563 |

**The split separates perfectly on P6 burial.** min(A) = 0.809 > max(B) = 0.698,
a gap of 0.111. Cluster A is remarkably tight — spread 0.013 across four
records and four different P4 chemistries — while B spreads 0.135.

`RESULT_epr_family.md` §6 recorded the A/B split as sitting at P6 (per-residue
CA deviation 2.17 Å at P6 against 0.04–0.27 elsewhere) and listed its cause as
unexplained. It is a burial difference at that residue.

## P4 chemistry does not predict the cluster

Cluster A contains **all four** chemistries — SER, SEP, E7P and OSE. Cluster B
contains SER, SEP, SEP. Whatever sets P6 burial here, it is not the P4
substituent: the same chemistry appears on both sides and all four chemistries
appear on one side.

## P4 burial independently replicates the Zhao P4 control

| P4 residue | records | P4 burial |
|---|---|---|
| SER | 7RZD, 7S8F | 0.385, 0.283 |
| SEP | 7RZJ, 7S8A, 7S8E | 0.459, 0.453, 0.432 |

**Phosphorylating P4 makes P4 more buried, not less** — every SEP record exceeds
every SER record. This is the same direction found in the Zhao family and is now
replicated on an independent scaffold, groove and allele. The intuitive story,
"a phosphate pushes its own residue out of the groove", is false in both
families. (7S79 is excluded here: E7P lacks the shared CB and OG atoms, and the script
refuses rather than reporting a non-comparable column. **7S7D is excluded for a
different reason, and this line stated it wrongly until 2026-12-11**: OSE has
both CB and OG and scores cleanly at **0.393**. It is left out because
O-sulfo-serine is neither SER nor SEP, so it belongs to neither column of a
SER-vs-SEP contrast -- not because the atom set is short. Including it changes
nothing: 0.393 sits between the SER pair and the SEP trio and the claim is about
those two groups.)

**Register-shift note, 2026-12-11.** `scripts/pser_sasa.py` carried
`MODIFIED = {"SEP","TPO","PTR"}`, which omitted E7P and OSE. gemmi reports those
two as non-amino-acids, so `polymer_residues()` deleted them from the peptide and
shifted every position at or after them by one: "P6" on 7S79 and 7S7D was scored
as **HIS**, and "P4" as PRO. The shared-atom guard refused both records, so **no
wrong number ever entered this report** -- but the table's 7S79 and 7S7D rows
could not be reproduced from the committed script until the set was completed.
With the fix all seven P6 rows reproduce exactly, including **7S79 0.813** and
**7S7D 0.809**, both now correctly reading SER at P6. The headline is unaffected:
min(A) = 0.809 > max(B) = 0.698.

## What this does and does not establish

**Does:** P6 burial is bimodal in a second, independent peptide family, on the
same residue and the same axis as the Zhao finding, with perfect cluster
separation. The phenomenon is not peculiar to one deposition group.

**Does not:** this is a smaller effect than Zhao's. Both EPR clusters are
*fairly buried* (0.56–0.82); the Zhao family spans 0.109 to 0.944. EPR is a
shift along the axis, not the buried-to-exposed swing. Nor does this show the
models fail on it — **no predictions were measured**, because
`runs/eval_val99/*/structures/` holds coordinate dumps only for the Zhao four
and three exact-match records. The EPR arm was never dumped. Testing whether
Boltz reproduces this split needs a re-run of the eval with dumps enabled for
these seven records.

n = 7, clusters of 4 and 3. The direction is clean; the statistics are not there.

## Landmines found while doing this

- **Four of the seven put the peptide on auth chain E**, not C. The hardcoded
  C/A/B assumption dropped them silently with "has no chain C". Chains are now
  resolved from `data/chain_selection.json`.
- **7S79 and 7S7D model only 8 peptide residues**, the modified P4 not being
  part of the polymer chain, so sequence position 6 is modelled index 5. Asking
  for "position 6" in those two returns HIS, which is sequence P7. Any
  per-position comparison across this family must check the residue name it got.

---

## CAVEATS added 2026-12-09

### 1. A deposition-batch confound separates the clusters as cleanly as the structure does

| record | cluster | deposited |
|---|---|---|
| 7RZD, 7RZJ | A | 2021-08-27 |
| 7S79, 7S7D | A | 2021-09-15 |
| 7S8F, 7S8E, 7S8A | **B** | **2021-09-17** |

Cluster B is exactly the 2021-09-17 deposition batch, 3 of 3 against 4 of 4.
Any claim that the A/B split is a conformational phenomenon must contend with
the possibility that it is a batch, a crystallisation campaign or a refinement
protocol. The split is 4 + 3; no statistic distinguishes those explanations at
that n. **State the confound whenever the split is stated.**

Two things argue against the trivial reading and should be stated with it:
7S8F and 7S8E are isomorphous with the cluster-A structures (same space group,
cells inside A's own range) yet take conformer B, while 7S8A is in a different
lattice entirely and also takes conformer B. Identical lattice giving different
conformers, and different lattice giving the same conformer, is not what a pure
crystal-form artifact looks like.

### 2. The burial numbers carry the same disorder confound as the Zhao family

See the caveat appended to `RESULT_sasa.md`. The `B/meanB` column now printed by
`scripts/pser_sasa.py` applies here too, and the 0.111 separation between
min(A) and max(B) is a gap between side chains of differing determination.

### 3. An altloc reconciliation is outstanding

An independent reimplementation reproduced 9 of 11 burial values exactly and
differed on precisely the two records with alternate conformers modelled in the
groove -- 7S8F (0.698 here vs 0.737) and 7S8E (0.660 vs 0.695). Both differences
are ~+0.037 and in the same direction, which points at altloc handling rather
than at the SASA itself. `pser_sasa.py` calls `remove_alternative_conformations()`
AND filters on altloc in two other places, so the interaction needs checking.
It does not reverse the cluster separation -- 0.737 and 0.695 are still below
min(A) = 0.809 -- but the exact gap is uncertain by about 0.04.
