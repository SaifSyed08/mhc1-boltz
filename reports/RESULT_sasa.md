# BANNER 2026-12-12 — TWO CONVENTIONS IN ONE FILE; QUOTE ONLY §105-147

**Do not quote the P6 burial numbers in lines 1-104 or 158-226.** They are on the
`pser_sasa.py:152` convention (SEP's own phosphate atoms dropped): 7DYN 0.043,
7CIS 0.285. The mid-file correction at **:105-147** moves to the pipeline
convention (phosphate kept as occluder): **7DYN 0.109**, 7CIS 0.309, and **:147
rules that those are the figures to quote.** The old numbers were never struck
from the surrounding text, so this file contradicts itself by a factor of ~2.5
on 7DYN depending on which paragraph you read.

**Additionally, every 7CIS figure in this file is withdrawn** — 0.285 and 0.309
are the same **register-shifted (+1) residue**, i.e. not P6 at all
(`RESULT_epr_p6_burial.md:14`, `RESULT_p6_burial_predicted_engines.md:135-139`,
`RESULT_p6_per_deposit.md:33`).

**Consequence for the headline:** "phosphorylated P6 separates perfectly from
unphosphorylated, gap 0.251" (:39-49) is built from 7DYN 0.043 and 7CIS 0.285 —
one superseded value and one withdrawn one. The corrected gap is **0.427 on n=1
exposed structure** (`RESULT_p6_per_deposit.md:50`). Authority for the
convention ruling: **this file, :105-147**. Full conflict map:
`INDEX_CONFLICTS.md` A-cluster and B2.

---

# Solvent accessibility at P6: the ground truth Ernest asked for

Computed 2026-12-07 on the backup machine, blind. The previous machine's
`pser_sasa.py` was lost unpushed, so this is an independent rewrite from the
four deposited structures re-fetched from RCSB, with the earlier figures
deliberately not consulted until after the numbers were in.

Reproduce with `python scripts/pser_sasa.py` (needs numpy, freesasa, gemmi).

## Method, and what the number is not

`burial = 1 - SASA(residue, in complex) / SASA(residue, peptide alone)`, where the
reference is the same coordinates with the MHC chains deleted. Lee-Richards,
probe 1.4 A, 100 slices, explicit radii stated in the script. Shared-atom column
throughout: only atoms present in both SER and SEP (N, CA, C, O, CB, OG), because
a phosphate adds four atoms and roughly 90 A^2 of reference surface and shifts
the all-atom number for exactly the structures the hypothesis is about.

Two limits to state with any number quoted from here:

- **The denominator is conformation-dependent.** SASA(peptide alone) ranges 66 to
  100 A^2 at P6 across these four. A residue that swings out of the groove also
  changes its own reference, so burial is a ratio of two quantities that both
  move, not a pure measure of occlusion.
- **7CIS is a 9-mer.** Its P6 is a sequence-position match to the 10-mers, not a
  verified structural register match; one fewer residue spans the same groove.

Beta-2 microglobulin makes no difference: `--no-b2m` reproduces every figure to
the last printed digit, because b2m is nowhere near the groove. Probe radius does
matter, and 1.4 A is assumed everywhere below (at 1.2 A, 7CIR's P6 reads 0.820
rather than 0.944).

## P6: the hypothesis holds at the crystal level

| record | P6 residue | P6 phosphorylated | SASA alone | in complex | burial |
|---|---|---|---|---|---|
| 7CIQ | SER | no | 72.10 | 33.48 | 0.536 |
| 7CIR | SER | no | 66.33 | 3.74 | **0.944** |
| 7DYN | SEP | yes | 92.86 | 88.89 | **0.043** |
| 7CIS | SEP | yes | 99.53 | 71.18 | 0.285 |

The two phosphorylated structures separate perfectly from the two
unphosphorylated ones: the most buried phosphorylated P6 (0.285) is less buried
than the least buried unphosphorylated P6 (0.536). Buried to exposed on
phosphorylation, measured on side-chain surface rather than inferred from a
backbone deviation.

**The separation is smaller than the variation inside each group.** The gap
between the groups is 0.251. The spread between the two unphosphorylated
structures alone is 0.408, and between the two phosphorylated ones 0.242. With
two structures per group a perfect split is also what you get from any ordering
with probability 1/3. This is evidence consistent with the hypothesis, not a
test of it.

## P4 is an internal control, and it argues against the general mechanism

7CIQ carries an unmodified SER at P4; the other three carry SEP there. Same
structures, same metric, same column.

| record | P4 residue | P4 phosphorylated | burial |
|---|---|---|---|
| 7CIQ | SER | no | 0.333 |
| 7CIR | SEP | yes | 0.353 |
| 7DYN | SEP | yes | 0.528 |
| 7CIS | SEP | yes | 0.387 |

Phosphorylating P4 does not expose P4. All three phosphorylated structures are
*more* buried at P4 than the unphosphorylated one, 7DYN markedly so. So
"a phosphate exposes the residue carrying it" is false inside this very set.

This is worth more than the P6 table on its own. It means the P6 effect is
specific to P6 rather than a general consequence of adding a phosphate, and the
control is internal to the four structures rather than borrowed. Caveat: n = 1
unphosphorylated against n = 3 phosphorylated at P4, so the direction is clear
but the comparison is thin.

## P6 has the largest range of any position, but is not uniquely mobile

All-atom column, every position, all four structures (all-atom here only to span
residues that are not SER/SEP; the SER/SEP positions above use shared-atom):

| position | residue | burial range across the four |
|---|---|---|
| P1 | ARG | 0.806 - 0.860 (0.054) |
| P2 | ARG | 0.983 - 0.989 (0.006) |
| P3 | PHE | 0.768 - 0.941 (0.173) |
| P4 | SER/SEP | 0.285 - 0.550 (0.265) |
| P5 | ARG | 0.245 - 0.338 (0.093) |
| P6 | SER/SEP | 0.022 - 0.944 (**0.922**) |
| P7 | PRO | 0.513 - 0.891 (0.378) |
| P8 | ILE | 0.184 - 0.795 (0.611) |
| P9 | ARG | 0.326 - 0.981 (0.655) |
| P10 | ARG | 0.978 - 0.987 (0.009) |

The anchors behave exactly as the CA analysis said: P2 and the C-terminal anchor
are fully occluded and agree to within 0.01 across all four structures, and P1 to
within 0.05. P6 has the largest range of any position by a wide margin.

But P8 ranges 0.611 and is not phosphorylated in any of the four, and P9 ranges
0.655 (carried by 7CIS, where the 9-mer's register differs). This is the same
caveat the CA analysis produced, where the largest 7CIQ-to-7CIR movement was
4.67 A at P7 rather than at P6: **the centre of this peptide is mobile
generally.** P6's range is the largest, not uniquely large.

## CORRECTION: the figure I said did not reproduce, does

**Everything in this section below was wrong, and `scripts/pred_sasa.py` found
it the same day.** The 0.11 figure reproduces exactly -- 0.109 -- when burial is
computed the way the prediction pipeline computes it. The lost script was right
and this report's complaint about it was wrong.

Dump-truth against this file's mmCIF numbers:

| record | this file (mmCIF) | dump truth | recorded in session |
|---|---|---|---|
| 7CIQ | 0.536 | 0.536 | - |
| 7CIR | 0.944 | 0.944 | 0.94 |
| 7DYN | 0.043 | **0.109** | **0.11** |
| 7CIS | 0.285 | 0.309 | - |

**The cause, verified at the line (2026-12-07).** An earlier version of this
correction blamed the dump's `resolved` mask. That was wrong. The two scripts
differ in whether the target residue's **own phosphate group** stays in the SASA
system as an occluder:

- `scripts/pser_sasa.py:182` builds the reference from
  `[r for r in peptide if r is not target]`, so every atom of the target residue
  outside `SHARED_SER_SEP` -- for SEP that is P, O1P, O2P, O3P -- is **dropped
  from the system entirely**.
- `scripts/pred_sasa.py:114` builds it from all peptide atoms minus the target's
  shared atoms, so those same phosphate atoms **remain and occlude OG**.

The phosphate sits directly over OG, so including it shrinks both the reference
and the complexed area and changes their ratio. Measured on 7DYN's shared atoms:
reference area **92.86 A^2** with the phosphate dropped against **36.40 A^2**
with it retained.

This predicts exactly the pattern in the table: 7CIQ and 7CIR carry SER at P6,
have no phosphate to drop, and agree to three decimals; only the SEP records
(7DYN, 7CIS) diverge.

Neither convention is wrong, but they answer different questions -- "how exposed
is the serine scaffold if the phosphate were not there" against "how exposed is
it in the actual molecule". The second is the one comparable to the model
numbers. So the shared-atom column spans **0.94 to 0.11** on the pipeline's
convention, as originally recorded, and 0.94 to 0.04 on the mmCIF script's.
Quote the dump figures.

It also means a line used elsewhere -- "shared atoms, so the phosphate's own
surface does not flatter the comparison" -- **does not hold** for the dump
convention. There the phosphate is present and does occlude; what is shared is
only which atoms are *measured*, not which are present.

The lesson is the one the audit rule already encodes: a figure that does not
reproduce is a hypothesis about an error, not a finding. I published the
complaint before I had the second atom set to test it against.

## Superseded: the original non-reproduction claim

The lost script's shared-atom column was recorded as spanning **0.94 to 0.11**.
The 0.94 reproduces exactly (7CIR, 0.944), and so does the within-pair move the
audit used to retract the burial-to-error story: 7CIR minus 7CIQ is 0.408 here
against 0.41 recorded.

**The 0.11 does not reproduce.** The most exposed P6 here is 7DYN at 0.043, and
no setting tried reaches 0.11: Shrake-Rupley instead of Lee-Richards gives 0.042,
all-atom gives 0.022, probe 1.2 A gives 0.047, dropping b2m changes nothing, and
7CIS, the next candidate for the low end, is 0.285.

**This paragraph is retracted.** It said the deck and the email needed
correcting. They do not: 0.11 was right. The cause was not a different
denominator but a different atom set, and it was checkable after all.

That is the argument for the blind rewrite rather than a transcription: the
figures that mattered to the retraction reproduced, and the one that did not was
on a slide.

## What this does and does not license

Safe to say: in the deposited structures, P6 is buried when unmodified and
exposed when phosphorylated, measured on side-chain accessibility; and the effect
is specific to P6, since phosphorylating P4 does not expose P4.

Not licensed: anything about what the *model* does with P6. Accessibility has
still never been computed on a predicted structure. That is the claim that was
withdrawn on 2026-12-07 and it stays withdrawn until the predicted coordinates
are pulled from LS6 and run through this same script. That is the next step, and
it is cheap.

---

## CAVEAT added 2026-12-09: burial is confounded with how well the side chain was determined

`scripts/pser_sasa.py` now prints a `B/meanB` column -- the measured side
chain's mean B-factor over the whole structure's -- because the two cannot
honestly be reported apart.

| record | P6 | burial | side-chain B | structure mean B | B/meanB |
|---|---|---|---|---|---|
| 7CIR | SER | 0.944 | 25.0 | 24.8 | **1.01** |
| 7CIQ | SER | 0.536 | 33.5 | 20.5 | 1.63 |
| 7CIS | SEP | 0.285 | 69.3 | 33.8 | **2.05** |
| 7DYN | SEP | 0.043 | 75.7 | 27.9 | **2.71** |

Over all eleven records in both families,
**Spearman(P6 burial, B/meanB) = -0.636**: the less buried a P6 side chain, the
more mobile it is. The headline contrast -- 7CIR at 0.944 against 7DYN at 0.043
-- is also the contrast between the best-determined and the worst-determined P6
side chain in the set.

**This does not refute the finding.** A phosphate evicted from the pocket and
projecting into solvent *should* be mobile; high B is what eviction looks like,
not evidence against it. The direction of the effect is unchanged and the
phosphorylated/unphosphorylated separation still holds.

**What it does change is how the numbers may be stated.** 0.043 is not a
measurement of a determined position; it is a burial computed over atoms with
B ~ 76 in a structure whose mean is 28. Quoting it to three decimal places
asserts a precision the crystallography does not support. Burial figures with
B/meanB >= 2 should be given as "essentially fully exposed" rather than as a
number, and any table carrying them must carry the B column beside them.

**Open, and worth an afternoon:** real-space correlation at P6 from the PDB
validation reports would sharpen this, and a composite-omit or polder map around
P6 would settle whether the modelled phosphate position is supported at all.
Neither is needed to state the result; both are needed to defend the decimals.
