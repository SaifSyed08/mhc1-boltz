# Triage: the tail of the 99, and a scoring gap found doing it

Run 2026-11-29 from `scripts/hard_peptides.py` over the per-record rows of the
four independently trained query-only checkpoints (two recipes x two training
runs) plus pretrained Boltz-1 with the full MSA. No new GPU time; everything
comes from evals already on disk.

Every number this project has reported is a median over 99 records. A median
cannot see the records that fail, which are the records Ernest asked about on
2026-10-12. This is the first look at the tail.

Claims are labelled **holds**, **suggestive** or **not supported**. Two passes
ran over this before it was written and both broke things in it; what they broke
is recorded in place rather than quietly fixed, because the broken versions are
the tempting ones.

**Standing caveat on replication.** The rule from `RESULT_seed2.md` is that a
claim counts only if all four checkpoints agree. That controls for training
noise, which is what flipped the last experiment, and for nothing else. All four
checkpoints see the same 99 records, so four agreeing columns are one observation
measured four times. Record sampling is the binding limit throughout and
retraining does not reduce it.

## 1. Modified peptide residues are silently excluded from the score. **holds**

14 of 99 records have a non-standard residue in the peptide, and in every one the
number of alpha carbons scored is exactly the peptide length minus the number of
modified residues. Six records carry the same phosphopeptide `EPRXPSHSM`.

| record | peptide chain | length | modified | Ca scored |
|---|---|---|---|---|
| 7cir | RRFXRSPIRR | 10 | 1 | 9 |
| 7cis | RRFXRXPIR | 9 | 2 | 7 |
| 7dyn | RRFXRXPIRR | 10 | 2 | 8 |
| 7rzj, 7s79, 7s7d, 7s8a, 7s8e | EPRXPSHSM | 9 | 1 | 8 |
| 7s7f | LPAXPAHQL | 9 | 1 | 8 |
| 6zky | RLPAKAPLX | 9 | 1 | 8 |
| 7ndt | VMAPRTLIX | 9 | 1 | 8 |
| 7ndu | RMYSPVSIX | 9 | 1 | 8 |
| 7p0a | KAPYNXATM | 9 | 1 | 8 |
| 7wt3 | XGANF | 5 | 1 | 4 |

The same cause explains the `pep_len` field, which is a **token** count rather
than a residue count: Boltz tokenises a non-standard residue one token per atom,
so a phosphoserine's ten atoms turn a 9mer into a logged "18mer". Do not use
`pep_len` as a length. `scripts/round6_lengths.py:5` reads it and is affected.

**The version of this that would have mattered does not hold.** If the remaining
residues were paired by position after the drop, an interior deletion would shift
every later residue and wreck the RMSD. Records with an interior drop at position
4 of 9 score 0.40 to 0.77 A, which cannot happen under a shifted pairing. So the
correspondence is by residue index and the only consequence is reduced coverage.

**It also does not inflate anything reported.** Excluding the 14 moves the
medians slightly the wrong way (abrupt run1 0.744 to 0.760) and drops the count
above 2.0 A by one. The earlier draft of this report said the dropped
phosphoserine was why 7cir looks hard. That was wrong: 7ciq is the same sequence
unmodified, scored on all 10 alpha carbons, and is just as hard (2.42 against
2.75). 7cir belongs in the hard list.

A further 4 records are short with no modified residue (7ow4 8 of 10, 7sih 8 of
9, 7t5m 17 of 20, 8d5n 15 of 16). Those are most likely unmodelled density,
which is correct behaviour. Not checked against the coordinate files, so not
claimed as a finding.

So this is a **design choice to revisit, not a crash**: phospho- and
otherwise-modified peptides are scored on a truncated peptide, and six of the 99
records are the same phosphopeptide. It matters for per-record work and for any
comparison against externally published numbers, which will not share the
convention. It does not retract any median.

## 2. The validation set is 70 peptides, not 99 records. **holds**

99 records, 70 distinct peptide sequences. `EPRSPSHSM` appears six times; nine
further sequences appear three times each. 70 is an upper bound, since
`EPRXPSHSM` and `EPRSPSHSM` count separately here and are the same peptide
phosphorylated or not.

**The held-out split is by record, not by peptide, and it leaks.** Added
2026-11-30. The 69 records outside subset30 are only **51 distinct sequences**,
counting a phosphopeptide and its unmodified twin as one. An earlier version of
this line also claimed "50 collapsing the phospho twins"; that came from a
different collapsing rule and could not be reproduced, so take 51. Nine
sequences appear in both subset30 and the
held-out 69, covering **18 of the 69 held-out records**; `EPRSPSHSM` is 1 in
subset30 and 5 in the held-out set. Checkpoints are selected on subset30, so
those 18 records carry a peptide the selection saw. "Played no part in picking
checkpoints" is true of the records and false of their peptides, and
`RESULT_seed2.md:31` and `RESULT_eval_round5_msa.md:11` both state it the loose
way. Clean distinct peptides after dropping the nine shared sequences: 42.

The leak favours the fine-tuned side only, since pretrained was never trained on
anything, so the 0.061 Å held-out margin over pretrained-with-MSA is an upper
bound. Redo the split by sequence before any further comparison, and recompute
with peptide as the unit.

**The recomputation, run 2026-11-30.** Clustering by peptide barely moves
anything, and sometimes sharpens it: abrupt run1 against pretrained-with-MSA on
all 99 goes from p = 0.0086 per record to p = 0.0056 clustered, because
collapsing a peptide's records removes within-peptide noise as well as
pseudo-replication. So the warning below was right that the per-record n is
wrong and wrong about which direction it costs.

What actually removes the significance is the leak. Cluster-bootstrap 95% CIs on
the paired median (10000 resamples of peptides, negative = fine-tuned better),
matched 3 samples against pretrained's 3:

| checkpoint | all 99 (70 pep) | held-out 69 (51 pep) | clean held-out (51 rec, 42 pep) |
|---|---|---|---|
| abrupt run1 | [-0.114, -0.018] | [-0.108, -0.002] | [-0.114, +0.001] |
| abrupt run2 | [-0.090, -0.010] | [-0.105, -0.011] | [-0.110, +0.009] |
| b9 run1 | [-0.088, +0.015] | [-0.072, +0.030] | [-0.062, +0.049] |
| b9 run2 | [-0.107, -0.025] | [-0.131, -0.037] | [-0.129, +0.009] |

~~On the clean set **no comparison excludes zero**, against four of eight on all 99
and three on the held-out 69.~~

> **REFUTED 2026-12-08** — see `reports/RESULT_msa_enabled_baseline.md`. The
> table above rests on `scripts/clustered_tests.py`'s peptide key,
> `seq.replace("X","?")`, which splits `EPRXPSHSM` from `EPRSPSHSM` and so gives
> 70 clusters instead of 69; and because **7S8A is in subset30**, correcting it
> also moves 7S79 out of the clean set (19 removed, not 18 — so 50 records / 41
> peptides, not 51/42). The CIs are also a bootstrap of the *pooled-record*
> median quoted beside a *clustered* median — the estimand mismatch
> `claim_checks.check_estimand` now refuses.
>
> Recomputed correctly, **4 of 9 arms exclude zero on the clean held-out set**
> (3 of 9 on the pooled-record estimand), not 0 of 8. The conclusion that
> survives is different and weaker than either version: the effect against the
> MSA-enabled baseline is **0.03–0.08 Å**, the size of same-recipe seed spread
> (~0.08 Å). The 0.171 Å figure this line formerly cited is an unpaired
> estimand and an acknowledged upper bound; see the banner in
> `RESULT_msa_enabled_baseline.md`. Formerly: "inside the 0.171 Å
> run-to-run spread, and two runs of the same recipe disagree (b9 run1 −0.001,
> b9 run2 −0.081). Treat it as consistent with a null because the effect is
> smaller than the noise, **not** because no interval clears zero. The significance came from records whose peptides
the checkpoint selection had already seen. `RESULT_round6.md:122-130` says to
claim that an MSA-free fine-tuned model matches pretrained with its MSA and not
that it beats it; this is now the direct evidence for that wording rather than a
matter of caution. The arm comparison is null on every set and every test.

Every sign test in this project has treated the 99 as independent, so those
p-values are optimistic, `RESULT_round6.md` included. The Round 6 MSA effects
(0.1 to 0.24 A at p < 0.0001) are large enough to survive it; the exact p-values
should not be quoted as they stand. **This report's own p-values carry the same
defect** and none of them should be read as more than a look.

## 3. The error is mostly peptide conformation, not entirely. **suggestive**

Of the 12 records that fail above 2.0 A in at least one checkpoint, 8 have a
wrong peptide shape and 4 have a roughly correct shape placed wrongly:

| record | len | worst | pep_internal | groove | reading |
|---|---|---|---|---|---|
| 7t5m | 20 | 5.15 | 3.58 | 0.85 | shape wrong |
| 8d5n | 16 | 3.89 | 2.65 | 0.76 | shape wrong |
| 6zkx | 12 | 3.12 | 1.34 | **1.60** | shape wrong, worst groove in the set |
| 7cir | 10 | 2.75 | 2.11 | 0.23 | shape wrong |
| 7ndq | 9 | 2.67 | 1.27 | 1.10 | shape ok, placement wrong |
| 7ciq | 10 | 2.42 | 2.13 | 0.29 | shape wrong |
| 7s8s | 10 | 2.39 | 1.63 | 0.51 | shape wrong |
| 7pb2 | 10 | 2.25 | 1.94 | 0.41 | shape wrong |
| 7ow6 | 10 | 2.21 | 1.94 | 0.38 | shape wrong |
| 7nmd | 9 | 2.13 | 0.43 | 0.40 | shape ok, placement wrong |
| 7ejn | 9 | 2.06 | 0.98 | 0.37 | shape ok, placement wrong |
| 7ejm | 9 | 2.01 | 1.12 | 0.42 | shape ok, placement wrong |

An earlier draft of this said "the MHC is never the problem" and "every failure
is peptide-side". Both are too strong, for two reasons. `groove_rmsd` is measured
**after superposing on the groove**, so a small value is partly built in and does
not clear the MHC. And 6zkx has the worst groove fit in the set at 1.60 A
alongside its failure, while four records fail on placement rather than shape.

`groove_rmsd` and `pep_internal` are logged per eval, not pooled, so every value
in this table is one draw of one checkpoint and does not meet this report's own
replication bar. Descriptive only.

What survives: the remaining headroom is mostly in the peptide, and a proper test
of the MHC's contribution needs superposition on a frame outside the groove
(the alpha3 domain or B2M). That has not been run.

## 4. 10mers look worse than 9mers, but it is carried by one peptide pair. **not established**

| stratum | n | abrupt run1 | abrupt run2 | b9 run1 | b9 run2 |
|---|---|---|---|---|---|
| 9mer | 74 | 0.694 | 0.726 | 0.705 | 0.710 |
| 10mer | 15 | 0.854 | 1.304 | 0.953 | 1.060 |
| 8mer | 4 | 0.680 | 0.784 | 0.768 | 1.183 |
| non-canonical | 6 | 2.186 | 2.112 | 1.623 | 2.013 |

10mers are worse in all four runs by +0.16 to +0.58 A. Mann-Whitney p is 0.07 to
0.14 and never clears 0.05 in any run or any formulation. Then the sensitivity
check:

| subset | abrupt run1 | abrupt run2 | b9 run1 | b9 run2 |
|---|---|---|---|---|
| all records | +0.160 | +0.578 | +0.248 | +0.350 |
| minus the 14 modified-residue records | +0.125 | +0.576 | +0.199 | +0.276 |
| minus those and 7cir/7ciq | **+0.050** | +0.329 | +0.124 | +0.215 |

7cir and 7ciq are `RRFSRSPIRR`, one phosphorylated and one not, so they are one
peptide in two states and 2 of only 8 distinct 10mer sequences. Taking them out
drops the gap to +0.05 A in one of the four runs, which is noise. The effect is
real in point estimate and not separable from a single hard peptide.

The failure count is worse than that: 5/15 in both abrupt runs (Fisher
p = 0.0001) against 2/15 in both b9 runs (p = 0.20, 0.13). **Do not quote a 33%
failure rate**, and do not quote the 0.0001; it is one recipe, and the threshold
at 2.0 A sits in the middle of where several 10mers lie, so three records moving
produces it.

The bulge mechanism (a 10mer cannot lie flat in a groove closed at both ends, so
it must bulge, and the register is not unique) is **an untested hypothesis**, not
an explanation. `pep_internal` for 10mers is 0.893 against 0.550 at p = 0.052,
but that is one checkpoint, one draw, and above the same 0.05 line this report
refuses elsewhere. It is also length-confounded, since RMSD over a longer peptide
is larger for the same per-residue error. Testing it needs per-residue deviation
along the peptide, which is not in the logged rows.

## 5. A hypothesis that is not supported, and a loose end. **not supported**

`VVVGADGVGK` scores 0.69 A in 7ow4 and about 2.2 A in 7ow6 and 7pb2. 7ow4 has no
TCR in the entry; the other two have TCR alpha and beta. That suggested the model
predicts the free peptide-MHC conformation and is scored against a TCR-remodelled
one.

Over all 99 there is no such effect. TCR-bound records (n=30) score 0.06 to 0.09
A **better** than free pMHC (n=69) at p = 0.33 to 0.91. That is a null at n=30,
not a refutation, and the earlier draft calling it "refuted" overstated it.

Two further reasons to drop it in both directions: 7ow4, the good record, is one
of the four scored on fewer alpha carbons than its peptide has (8 of 10), so the
original contrast was partly an atom-count artifact. And restricting to 9mers to
remove the length confound does **not** give a consistent direction (b9 run2 is
+0.029, the other three negative).

**The 7ow4 against 7ow6/7pb2 difference remains unexplained.** Same peptide, same
heavy-chain length, 1.5 A apart. Worth a look at the structures.

## 6. The persistently hard records are four, and three distinct peptides

Fail above 2.0 A in all four checkpoints: 7t5m (20, worst 5.15), 8d5n (16, 3.89),
7cir (10, 2.75), 7ciq (10, 2.42). 7cir and 7ciq are the same sequence, so these
are three peptides.

7t5m's peptide entity is annotated **Interleukin-27 receptor subunit alpha**, a
20-residue receptor fragment, and it is the worst record in the set. That points
at the curation filter rather than the model, and the right response is to audit
the filter against all 99 by a rule written in advance (peptide length band,
entity name, groove contact), not to delete the worst record after seeing that it
is the worst. The same rule has to decide 8d5n (16 residues) and 7wj3 (4
residues) rather than keeping one and showcasing the other, which is what the
earlier draft did.

Eight more records fail in some runs and not others (6zkx, 7ndq, 7s8s, 7pb2,
7ow6, 7nmd, 7ejn, 7ejm), 7nmd spanning 0.50 to 2.13 A across the four. Each
checkpoint was evaluated twice, so within-checkpoint repeat variance can separate
inference noise from training noise for these. Not yet run.

## 7. Dropping the MSA costs nothing, and that is the defensible version. **suggestive**

The four checkpoints are query-only; pretrained Boltz-1 here has the full MSA. So
this is the unfavourable comparison for the MSA-free claim.

| | records above 2.0 A |
|---|---|
| pretrained, full MSA | 9/99 |
| abrupt run1 / run2, no MSA | 8/99, 8/99 |
| b9 run1 / run2, no MSA | 7/99, 7/99 |

Paired over all 99: 0.847 to 0.755, paired median -0.048 A, better in 60/99,
p = 0.044. Then the sensitivity:

| subset | paired median | better | p |
|---|---|---|---|
| all 99 | -0.048 | 60/99 | 0.044 |
| minus 7wj3 and 7t5m | -0.046 | 58/97 | 0.067 |
| canonical 8 to 11mers only | -0.043 | 55/93 | 0.097 |

It does not survive removing two degenerate records. And the paired median of
0.048 A is at the 0.05 A training-seed noise floor measured in `RESULT_seed2.md`.

The comparison was also asymmetric: pretrained is a mean of 3 samples against a
median over the checkpoints' 6-sample means. Matched at 3 samples each it is
**stronger and consistent in all four runs**: paired median -0.036 to -0.069,
better in 60 to 67 of 99, p = 0.0006, 0.0024, 0.0046, 0.044. That is the better
test and it is the one to quote, with the caveat from section 2 that the records
are not independent.

The converse count, which the tail rows cannot show, because selecting records on
pretrained's failure guarantees some regression to the mean:

| checkpoint | newly failing | newly fixed |
|---|---|---|
| abrupt run1 / run2 | 3 (7ciq, 7cir, 7s8s) | 4 (7ndq, 7ow5, 7wj3, 8d5q) |
| b9 run1 | 4 (7ciq, 7cir, 7ejm, 7ejn) | 6 (6zkx, 7ow5, 7ow6, 7pb2, 7wj3, 8d5q) |
| b9 run2 | 3 (7ciq, 7cir, 7nmd) | 5 (7ow5, 7ow6, 7pb2, 7wj3, 8d5q) |

Traffic runs both ways and nets out at one or two records. The earlier draft said
fine-tuning "removes catastrophic failures". It does not: 7 to 8 failures remain,
and the single rescue it leaned on (7wj3, 15.26 A to 1.05 A) is a 4-residue
ligand, one of the records section 6 says is a curation question.

Note that **7cir and 7ciq fail under every fine-tuned checkpoint and are fine
under pretrained.** Fine-tuning made that phosphopeptide pair worse, and it is
the same pair carrying the 10mer gap in section 4.

**The defensible claim is: dropping the MSA costs nothing and may gain a little.**
That is still the useful result, because it is what makes MSA-free training worth
doing. "Beats stock Boltz-1" and "removes catastrophic failures" are not
supported.

## 8. One conformation per sequence. The pattern replicates; the wrong pick does not

Added 2026-12-02 from `scripts/which_conformer.py`, now generalised to take any
set of records and group them by peptide sequence. Coordinates come from the
11 records dumped by job 3625699. One checkpoint, three diffusion samples each.

**The per-position deviation, which section 4 said was not in the logged rows.**
`RRFSRSPIRR` in 7ciq (unmodified), 7cir (pSer4) and 7dyn (pSer4+pSer6), all CA
present at positions 1 to 10, superposed on the first 180 groove CA and compared
in place. Residues are paired by residue key, not by array order; pairing by
order is what produced the retracted `VVVGADGVGK` spread figure earlier.

| pair | groove fit | P1 | P2 | P3 | P4 | P5 | P6 | P7 | P8 | P9 | P10 | RMSD |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7ciq vs 7cir | 0.32 over 280 | 0.13 | 0.17 | 0.19 | 0.20 | 0.92 | 1.65 | 4.58 | 2.48 | 1.39 | 0.25 | 1.81 |
| 7ciq vs 7dyn | 0.34 over 279 | 0.32 | 0.18 | 0.28 | 0.30 | 1.45 | 5.61 | 3.77 | 2.04 | 1.17 | 0.23 | 2.32 |
| 7cir vs 7dyn | 0.20 over 279 | 0.22 | 0.22 | 0.35 | 0.28 | 2.23 | 6.75 | 2.83 | 2.10 | 0.27 | 0.07 | 2.52 |

So the anchors really are shared: P1 to P4 and P10 agree to 0.35 A across all
three entries, while the centre moves up to 6.75 A at P6. This is the figure
quoted outside the repo as "identical anchors, bulges up to 6.8 A apart at P6",
and it checks out, with the caveat that the 6.75 A is the 7cir/7dyn pair; the
7ciq/7cir maximum is 4.58 A and sits at P7, not P6. Superposing on the peptide
instead moves the maxima to 3.94, 4.74 and 5.60 A, which is why the frame has to
be stated with the number.

**The generalisation, and what it costs.** Updated 2026-12-03 after job 3635665
(24 min, `gpu-a100-dev`, pretrained query-only) dumped the rest of the two
nine-mer families. Of 14 dumped records, five peptide sequences now have more
than one entry. The job was asked for five records and wrote three: `5im7` and
`5inc` are pre-2021-10-01 and so are not in the 99, which is the right
behaviour, not a failure. Within the 99 both families are now complete.

| sequence | entries | truth-to-truth | nearest, 9 or 6 samples |
|---|---|---|---|
| RRFSRSPIRR | 7ciq, 7cir, 7dyn | 1.61, 2.10, 2.16 | 9/9 nearest 7dyn (0.40 to 0.93 against 1.80 to 2.48) |
| VVVGADGVGK | 7ow4, 7ow6, 7pb2 | 1.31, 1.38, 0.23 | 8/9 nearest 7ow4 (0.55 to 1.02 against 1.02 to 1.29) |
| VVVGAGGVGK | 7ow3, 7ow5 | 1.99 | 3 nearest 7ow3, 3 nearest 7ow5, all within 0.87 to 1.79 |
| QASQEVKNW | 7r7v, 7r7x, 7r80 | 0.17, 0.19, 0.24 | vacuous: the truths agree, column gaps are 0.01 to 0.08 |
| QATQEVKNW | 7r7w, 7r7y | 0.11 | vacuous: the truths agree, column gaps are 0.00 to 0.04 |

**What replicates is "one conformation per sequence, regardless of input".** Two
of the three families commit to a single basin whatever record was fed in. For
`RRFSRSPIRR` the input varies by phosphorylation state and the output does not;
for `VVVGADGVGK` the input varies by whether a TCR is present and the output
does not. The third family does not commit at all: predictions land between the
two deposited basins, 1.99 A apart, and split 3/3.

**What does not generalise is the direction of the error.** Landing on the
di-phosphorylated conformer for a sequence given in three phosphorylation states
is specific to `RRFSRSPIRR`. Three families, three behaviours. Any sentence that
turns this into a mechanism is one peptide dressed up as a rule.

**The two nine-mer families cannot test conformer choice, and that is the
answer.** Their deposited structures agree to 0.11 to 0.24 A, so there is no
second conformation to choose between and the nearest-truth column separates by
0.01 to 0.08 A, which is noise. The test is vacuous here by construction. It is
still worth recording: of five repeated sequences, two carry real conformational
spread, one carries a borderline 1.3 A, and two carry none. Conformational
plasticity is the exception among repeated sequences in this set, and
`RRFSRSPIRR` in a B*27 groove is the documented case of it, not the type.

**A case against "regardless of input", found the same way.** In `QATQEVKNW` the
two deposited structures agree to 0.11 A, yet the three predictions made from
`7r7w` sit 0.24, 0.47 and 0.80 A from the truth while the three from `7r7y` sit
1.79, 1.67 and 1.84 A. The gap between the two input groups is wider than either
group's own diffusion spread, so it is not sampling noise. The records differ
only in how much of the construct was modelled: heavy chain 278 against 276
residues, b2m 100 against 99. So the output is NOT invariant to the input in
general. What the RRFSRSPIRR family shows is invariance across phosphorylation
state with the construct held identical at 276 and 100, which is the narrower
claim and the one to make. Whether a two-residue truncation really moves a
peptide prediction by 1.2 A, or whether this is an artefact of scoring two
different constructs on one common position set, is untested and cheap to test.

**It does touch section 5, in the direction section 5 rejected.** Section 5
found no TCR effect over all 99 records, n=30, a null rather than a refutation.
Here, at the coordinate level, `VVVGADGVGK` predictions sit nearest 7ow4, the
one entry with no TCR, in 8 of 9 samples, which is what "predicts the free
conformation and is scored against a TCR-remodelled one" predicts. One family is
not evidence against an aggregate null, and 7ow6 and 7pb2 are only 0.23 A apart
so there are two conformers here and not three. It is the cheapest reason yet to
look at those structures, which section 5 already asked for.

**Limits.** One checkpoint, three samples per record, three families, and the
two nine-mer families that would have widened it are one record each on disk.

## What to do next

1. **Decide the policy on modified residues** in the eval callback, and state it
   in the report rather than leaving it implicit. Either score them (a design
   change) or exclude them and say so. Six of the 99 records are one
   phosphopeptide, so the choice is not cosmetic. Stop using `pep_len` as a
   length and fix `scripts/round6_lengths.py:5`.
2. **Audit the curation filter against all 99 by a rule fixed in advance.** 7t5m
   is an interleukin receptor subunit in a class-I set, which means the filter is
   leaky and other records may be mislabelled. Report results with and without
   whatever the rule excludes.
3. **Recompute the project's p-values clustered by peptide sequence.** Round 6's
   conclusions will survive; its p-values as written will not.
4. **Do not spend GPU on the 9 versus 10mer question.** With 8 distinct 10mer
   sequences, two of which are one peptide, retraining cannot settle it. It can
   be settled cheaply by inference on more 10mer structures, which is a data
   question, not a compute one.
5. **Look at 7ow4 against 7ow6 and 7pb2** in the structures. Same peptide, 1.5 A
   apart, and the TCR explanation is not supported.
6. Within-checkpoint repeat variance is already on disk for all four. Use it to
   split inference noise from training noise on the eight unstable records.
