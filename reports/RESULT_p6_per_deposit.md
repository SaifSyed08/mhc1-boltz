# P6 burial per deposit, with the spread: the claim holds only among the 10-mers, on n=1

2026-12-10. Run because `RESULT_ciq_cir_anomaly.md` found the zhao deposits
disagree by 1.84-2.97 Å in the peptide centre, with P6 the worst position
(6.77 Å between 7CIR and 7DYN). P6 burial is what topic 3 rests on, so the
question is whether the buried/exposed split is a phosphorylation effect or
crystal-to-crystal variation that happens to land at P6.

`freesasa` had to be reinstalled: the machine that had it is gone, and it was
absent from both this Mac and LS6. The burial pipeline reproduces its recorded
values exactly (0.536 / 0.944 / 0.043 / 0.285), so nothing below is a
re-derivation artefact.

**Convention note added 2026-12-11.** That regression check is valid -- it
reproduces `pser_sasa.py`'s numbers exactly, which is what a regression check
should do. But `pser_sasa.py:182` drops SEP's own P/O1P/O2P/O3P from the system
entirely, while `pred_sasa.py:114` keeps them as occluders over OG and returns
**0.109** for 7DYN. `RESULT_sasa.md:105-155` adjudicated this and concluded
verbatim "Quote the dump figures." The figure to quote is therefore **0.109**,
and the swing is **0.944 -> 0.109 = -0.835**. Both numbers are correct for their
own convention; only one is the one to publish.

## 1. Burial per deposit, and the spread inside each group

P6, shared-atom basis (N, CA, C, O, CB, OG -- the atoms SER and SEP share, so a
phosphate's own ~150 Å² of extra surface cannot flatter the modified records):

| record | P6 residue | burial | B/meanB |
|---|---|---|---|
| 7CIQ | SER | 0.536 | 1.63 |
| 7CIR | SER | **0.944** | 1.01 |
| 7DYN | SEP | **0.109** (0.043 on the `pser_sasa` convention) | 1.85 on the six scored atoms (2.71 over all SEP atoms, which this table does not measure) |
| ~~7CIS~~ | ~~SEP~~ | ~~0.285~~ **WITHDRAWN** | register-shifted, see below |

Note 7CIR carries SEP at **P4**, not P6; its P6 is an unmodified serine. Putting
it in the wrong group inverts the whole result.

**7CIS is withdrawn: it is register-shifted, not merely poorly determined.**
Superposing on chain-A CA 1-180 (Kabsch RMSD 0.19 A) puts 7CIS's P6 CA **2.61 A
from 7CIR's P7** and **0.51 A from 7DYN's P7 (PRO)**, against 4.03 A from
7DYN's own P6. From index 6 onward 7CIS is offset by +1, so its "P6" is not the
same position as the others' and it cannot sit in either group.

| group | n | burial | spread |
|---|---|---|---|
| P6 unmodified (7CIQ, 7CIR) | 2 | 0.536 - 0.944 | **0.408** |
| P6 phosphorylated (7DYN) | **1** | 0.109 | n/a at n=1 |

The groups still do not overlap and the cross-group gap grows (7CIQ 0.536 vs
7DYN 0.109 = **0.427**), but **the exposed group is now a single structure**, so
"the ranges do not overlap" is no longer a statement about two populations.

**And the attribution is not identified.** 7CIQ and 7CIR differ **only at P4** --
P6 is unmodified SER in both -- yet their P6 burial differs by **0.408**, half
the headline swing, from a modification two residues away. The largest backbone
excursion between them is at **P7 (4.67 A)**, not P6. So at n=1 per cell the P6-
specific share of the -0.835 swing cannot be separated from the remote effect.

A contact census bounds it better than burial does, because it is a count and a
distance rather than a ratio: MHC/b2m heavy atoms within 8 A of P6's side chain
are **7CIQ 91, 7CIR 108, 7DYN 10**. The P4-only change moves it by 17 atoms; P6
phosphorylation moves it by 98. On that metric the P6-specific effect is ~6x the
remote one.

**Resolution confound, to state rather than wait to be asked:** the exposed
structure is also among the lowest-resolution (1.59 / 1.81 A buried vs 2.00 /
2.10 A exposed), rank-correlated with the claimed burial order. It does not
explain a 6.8 A displacement, but it is the first question a crystallographer
asks.

**That gap is smaller than the spread inside the unmodified group.** The split
is real on these four structures but the margin is narrower than the
crystal-to-crystal variation, with two records per group, and **both
phosphorylated records are the two flagged as poorly determined** (B/meanB 2.05
and, for 7DYN, **1.85 on the six atoms burial actually scores** -- the 2.71
figure covers all SEP atoms including the phosphate, which this table does not
measure, and 1.85 is *below* the 2.0 threshold this report's own method applies;
see `RESULT_p6_burial_predicted_engines.md:148`). The entire "exposed" group is the part of the data the B-factors say
not to quote to three decimals.

## 2. The geometry null, which avoids the SASA denominator problem

Burial is a ratio whose denominator moves with conformation -- the script says
so itself. P6 CA displacement between deposits does not have that problem. If
the movement is chemistry, P6 should move most when the two deposits *disagree*
on P6's modification state, and not otherwise.

| pair | P6 state | P6 dev | worst position |
|---|---|---|---|
| 7CIQ/7CIR | SER/SER — same | 1.71 | P7 (4.67) |
| 7CIS/7DYN | SEP/SEP — **same** | **4.03** | **P6** |
| 7CIQ/7CIS | SER/SEP — diff | 3.25 | P9 (3.78) |
| 7CIR/7CIS | SER/SEP — diff | 4.48 | P7 (5.19) |
| 7CIQ/7DYN | SER/SEP — diff | 5.61 | **P6** |
| 7CIR/7DYN | SER/SEP — diff | 6.77 | **P6** |

| record set | same-state P6 dev | cross-state P6 dev | ratio |
|---|---|---|---|
| all four | 1.71 - 4.03 (n=2) | 3.25 - 6.77 (n=4) | **0.81×** |
| 10-mers only | 1.71 (n=1) | 5.61 - 6.77 (n=2) | **3.27×** |

**On all four records the grouping does not separate.** 7CIS and 7DYN are both
SEP at P6 and their P6 CAs are 4.03 Å apart -- with P6 the maximum-displacement
position in that pair. That is within-state variation at P6 almost as large as
the cross-state variation. The ratio is 0.81, i.e. the wrong side of 1.

**Restricted to the three 10-mers it separates cleanly, 3.27×**, and P6 is the
maximum-displacement position in both cross-state pairs and in neither
same-state pair. But that rests on **one** same-state pair.

7CIS is a 9-mer, so its "P6" is a sequence-position match and not a verified
structural register match -- which is a legitimate reason to set it aside, and
is already flagged in `RESULT_sasa.md`. It is also the only same-state
comparison that would test the claim, so setting it aside removes the test.

## 3. What this does to the centrepiece

The P6 story is **not refuted**, and the direction of every number is what the
hypothesis predicts. What it does not have is a demonstrated separation from
crystal-to-crystal variation:

- Supported: among 10-mers, P6 moves 5.6-6.8 Å across modification state and
  1.7 Å within it, and P6 is the maximal position exactly in the cross-state
  pairs. Burial ranges do not overlap.
- Not supported: that this survives the only available same-state control. It
  does not. Including 7CIS, the ratio is 0.81.
- Not supported: any three-decimal burial figure for 7DYN or 7CIS, on their own
  B-factors.

**So the honest claim is "consistent with a phosphorylation effect at P6,
n=1 same-state control, not separated from crystal variation" -- not "the
crystal says buried and the model says exposed."** The model-side result is
untouched by this: the model emits one default P6 conformer regardless of
chemistry, and that is a statement about the model, measured against whichever
deposit, and it does not depend on the crystals agreeing.

## 4. What would close it

More same-state pairs. The requirement is two or more deposits of the *same*
peptide, the *same* allele and the *same* P6 modification state -- which is what
7CIQ/7CIR gives for SER and 7CIS/7DYN gives for SEP, and both are n=1 once the
register confound is taken seriously. The EPR family has seven records of
`EPRSPSHSM` with chemistry varying at P4, and `RESULT_epr_family.md` reports an
unexplained structural A/B split at P6. **That family is the natural place to
get a real same-state spread, and it has not been used for this.** It is
inference-free: the deposits are already on disk.

## 5. Reproduce

```
python3 -I scripts/pser_sasa.py                  # burial per deposit
python3 -I scripts/pser_sasa.py --all-positions  # P4 control
python3 -I scripts/deposit_disagreement.py       # pairwise + grouped P6
```

P4 control, unchanged and still clean: 7CIQ (SER at P4) 0.333 against 0.353,
0.528, 0.387 for the three SEP-at-P4 records. **Phosphorylating P4 does not
expose P4.** Whatever happens at P6 is not a general consequence of adding a
phosphate.
