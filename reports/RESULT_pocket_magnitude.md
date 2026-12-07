# Pocket conditioning: how big, not just how often

Recomputed 2026-12-07 on the backup machine. `scripts/pocket_magnitude.py` is a
blind rewrite of a script lost with the primary machine, run against the arm
outputs pulled from `runs/eval_pocket/` on LS6. Baseline is
`eval_val99/pretrained`, paired per record.

`round6_pockets.py` reports a paired median and a sign test, which cannot tell
"nothing moves" from "half improve a lot and half worsen a lot". This reports the
magnitude distribution, and separates the paired mean from the paired median,
because a single record can carry a mean and does.

## The four arms, and the control

| arm | tokens | paired median | paired mean | improved | p | abs > 0.5 A | abs < 0.1 A |
|---|---|---|---|---|---|---|---|
| plain (not pocket-free) | ~2 on 30% | +0.014 | +0.012 | 42/99 | 0.159 | 4 | 52 |
| pseudoseq | 34 | +0.012 | +0.015 | 46/99 | 0.547 | 8 | 57 |
| oracle | 34-43 | -0.016 | -0.189 | 57/99 | 0.159 | 7 | 47 |
| sparse4 | 4 | +0.000 | -0.124 | 49/99 | 1.000 | 4 | 51 |
| central4 | 4 | -0.006 | -0.125 | 52/99 | 0.688 | 7 | 54 |

**The conclusion stands: four pocket constructions, four nulls.** Every paired
median is inside 0.02 A, the smallest p across the arms is 0.159, and roughly
half of all 99 records move by less than 0.1 A in every arm. Pocket size was not
the explanation. Oracle-grade contacts aimed at the anchors (sparse4) and at the
central bulge (central4) are both null.

## One record carries the mean in three of the four arms

| arm | paired mean | mean without 7wj3 |
|---|---|---|
| oracle | -0.189 | -0.043 |
| sparse4 | -0.124 | **+0.022** |
| central4 | -0.125 | **+0.015** |

7wj3 goes 15.26 to 0.70 under oracle, 0.87 under sparse4 and 1.49 under
central4. **In sparse4 and central4, removing that one record flips the sign of
the mean.** The earlier write-up noted this for the oracle arm only; it is true
of three arms, and in two of them the apparent benefit is not merely reduced but
reversed. This is the strongest available argument for reading the paired median
rather than the mean, and it belongs in the report rather than in a footnote.

A detail worth keeping: 7wj3 is **not** rescued by `pseudoseq` (+0.037) or
`plain` (+0.376), only by the three arms whose tokens are chosen near the actual
peptide. Whatever the rescue is, the 34-position NetMHCpan pseudo-sequence does
not supply it and four peptide-proximal residues do. That is consistent with the
rescue being pure placement information, which is what the earlier audit
concluded on separate grounds: 7wj3 is scored on four alpha carbons and its
`pep_internal` is 0.06 to 0.90 against a `pep_rmsd` of 15, so the shape was
always right and only the position was wrong.

## The phosphopeptide family is untouched by every arm

| record | plain | pseudoseq | oracle | sparse4 | central4 | baseline |
|---|---|---|---|---|---|---|
| 7CIQ | -0.252 | -0.243 | -0.060 | -0.274 | +0.158 | 1.86 |
| 7CIR | +0.021 | +0.253 | +0.266 | +0.214 | +0.318 | 1.98 |
| 7DYN | +0.310 | +0.154 | +0.201 | -0.003 | +0.025 | 1.10 |
| 7CIS | +0.105 | -0.013 | +0.135 | +0.008 | +0.449 | 0.57 |

No arm helps 7CIR, and four of five make it worse. Contact conditioning is not a
route to the phosphopeptide problem.

## Reproduction status, and two figures that do not reproduce

**Against the committed `RESULT_round6.md` section 5, every shared figure matches
exactly:** plain +0.014 / 42-of-99 / p = 0.159, pseudoseq +0.012 / 46-of-99 /
p = 0.547, oracle -0.016 / 57-of-99 / p = 0.159. Three arms, nine figures, all
identical. That is good evidence this rewrite is faithful.

Against the **section 5a** table from the lost session, two things differ:

| figure | recorded in session | here |
|---|---|---|
| pseudoseq paired median, improved, p | +0.003, 48/99, 0.84 | +0.012, 46/99, 0.547 |
| oracle paired median | -0.031 | -0.016 |
| sparse4 paired median, improved, p | -0.003, 52/99, 0.69 | +0.000, 49/99, 1.000 |
| central4 paired median, improved, p | -0.014, 54/99, 0.42 | -0.006, 52/99, 0.688 |
| oracle paired mean | -0.201 | -0.189 |
| records moving > 0.5 A, oracle | 8 | 7 |
| records moving < 0.1 A, oracle | 48 | 47 |
| 7wj3 under oracle | 15.64 to 0.70 | 15.26 to 0.70 |
| 7t5m worse in all four pocket arms | yes, by 0.72 to 2.35 A | yes, by 0.104 to 1.733 A |

The 7wj3 baseline difference is explained: 15.64 is `plain`'s value and 15.26 is
pretrained's, so that one is a comparator label, not an error. The improved
counts are each 2 to 3 higher in the session record than here, consistently
across arms, which points at a different baseline or record set rather than
arithmetic. **The directions and the conclusion are unaffected -- all arms null,
7wj3 carries the mean, 7t5m worsens in all four -- but the specific medians, the
counts and the 7t5m range should not be quoted from the session record.**

Section 5a was committed in `8e25490` or `1606a69`, both of which died with the
machine, so the discrepancy cannot be traced to its source. The figures in this
file are the ones to use, and `scripts/pocket_magnitude.py` prints them.

## What it licenses

Unchanged from before, and worth restating precisely: this is a null about a
per-token tag in the single representation, on pretrained weights. `pocket_feature`
never enters the pair representation, so a genuine pairwise contact map was never
tested and cannot be tested in Boltz-1. Real contact conditioning is a Boltz-2
question, like templates.

The meeting line: "Size was not the reason, four tokens is null too. But
Boltz-1's pocket tag is per-token, not pairwise, so real contact conditioning is
a Boltz-2 question like templates are."
