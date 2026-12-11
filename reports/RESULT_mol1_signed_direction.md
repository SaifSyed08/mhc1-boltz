# Mol-1 has a phosphate switch, and the crystals cannot say whether it is right

**Status:** result, gated, rewritten after an independent audit broke the first
version. 8 distinct modified inputs, 5 of them sign-stable across seeds.

## RETRACTION, first

The first version of this file (commit 533f09c) led with **"the modification
moves the peptide, and the movement has no preferred direction — 5 toward the
crystal, 5 away, median +0.022 Å."** That headline is withdrawn. Three things
were wrong with it and all three were found by audit, not by me.

1. **The ten rows were not ten experiments.** 7RZJ, 7S8A and 7S8E have
   byte-identical inputs — same heavy chain, same β2m, same peptide
   `EPRSPSHSM`, same `CCD_SEP` at position 4, and the same MSA files. Their mod
   predictions sit 0.087–0.111 Å apart, i.e. at sampler noise. They are **one**
   experiment scored against three crystals, and they supplied *all* of the
   ">5× noise" evidence in the table.
2. **The 5/5 split was an alphabetical tiebreak.** The dedup across families was
   `setdefault`, which silently preferred the first family — cf0 over zhao, cf1
   over epr. 7CIR alone decides the headline: its sign is −0.030 in cf0 and
   +0.056 in zhao. Taking the other family gives 6 toward / 4 away. The
   superseded `RESULT_mol1_responds_but_not_correctly.md` had used the zhao
   value and had explicitly said to exclude 7CIR as noise on a bad prediction;
   the new file silently flipped that record's sign and then claimed to agree
   with the old one. It did not agree.
3. **"The measurement is precise to ~0.015 Å" was unearned.** Recomputed per
   seed, the three unmodified controls range over 0.019, 0.025 and **0.107** Å.
   The 0.015 Å figure was the coincidental agreement of three point estimates.
   The quoted median of +0.022 Å is below the seed-to-seed uncertainty of most
   of the records it was computed from, and three of the ten signs do not
   survive a change of seed at all.

A fourth claim was tautological rather than wrong. "The staged alignments
reproduce the generated ones" — the MSA files are **byte-identical** between the
two families, because `stage_msa_from_match.py` copies an alignment only on
exact sequence match. The staged file *is* the generated file. Those pairs are
still a useful measurement, but of run-to-run sampler reproducibility under
identical input across two separate SLURM jobs (0.001–0.086 Å), not of staging
provenance. Staging correctness rests on that script's own byte-equality
assertion and is not independently tested here.

`scripts/mod_direction.py` now prints all of this as **output** rather than
leaving it to prose: an input-signature hash per row, per-seed deltas with a
sign-stability verdict, the precision measured per seed from the controls, the
deposit-vs-deposit spread, and the tally under every defensible counting rule.
A caveat in prose does not survive being quoted; a column does.

## What the data actually support

**1. Mol-1 makes a large, reproducible, seed-stable conformational switch when
told a phosphate is present.** For the `EPRSPSHSM` input, mod vs nomod is
**1.164 Å** of peptide movement against 0.086 Å of within-arm sampling spread,
and the per-seed deltas vary by under 0.05 Å. This is not a marginal response.

**2. Mol-1 does not distinguish phosphoserine from its phosphonate analogue.**
7S79 carries **E7P**, not SEP — the first version mislabelled it `sep` and
folded it into an "n=8 phospho" group. Measured directly, on the same peptide:

| pair | peptide RMSD |
|---|---|
| within `7rzj_mod` (sampling noise) | 0.086 |
| `7s79_mod` (E7P) vs `7rzj_mod` (SEP) | **0.111** |
| `7s8a_mod` (SEP, identical input) vs `7rzj_mod` | 0.087 |
| `7s79_mod` vs `7s79_nomod` | **1.164** |

E7P and SEP predictions are as close to each other as two samples of the *same*
input, while either is 1.16 Å from unmodified. The model has a binary "there is
a phosphate here" switch, not a representation of the chemistry. That is a
sharper statement than anything in the first version, and the first version
hid it by mislabelling the record.

**3. The crystals cannot adjudicate the direction of that switch.** The six
deposits of this peptide fall into two conformational classes:

```
deposit-vs-deposit peptide CA RMSD, groove-framed
  7rzd vs 7s8f  0.742   (none / none)
  7s79 vs 7s8a  0.894   (e7p  / sep )
  7rzj vs 7s8a  0.870   (sep  / sep )
  7s79 vs 7s8e  0.824   (e7p  / sep )
  7rzj vs 7s8e  0.809   (sep  / sep )
  7s8a vs 7s8e  0.287   (sep  / sep )
  7rzj vs 7s79  0.089   (sep  / e7p )
```

Class A = {7RZD unmodified, 7RZJ SEP, 7S79 E7P}; class B = {7S8F unmodified,
7S8A SEP, 7S8E SEP}, **0.74–0.89 Å apart**. Mol-1's mod ensemble lands in class
A and its nomod ensemble in class B. So whether the 1.16 Å switch reads as
"toward the crystal" (+0.638 against 7RZJ) or "away from it" (−0.664 against
7S8E) is decided by **which PDB entry you score against**, and class membership
is *uncorrelated with phosphorylation* — each class contains both an unmodified
and a phosphorylated deposit of the same peptide. The crystals do not agree
among themselves about what the phosphate does, so they cannot grade the model.

This is the most important thing in the data and the first version did not
mention it.

**4. Response magnitude does not track the size of the chemical perturbation.**
The first version proposed that as the explanation for citrulline's weak
response. It is falsified in the same table: 7S7F and 7RZJ are both `CCD_SEP` at
position 4, and their response ratios are **0.99 and 11.31** — an 11-fold
difference on the same modification at the same position. The honest phospho
range is **0.99–11.31**, not the "2.3–11.3" the first version quoted, which
silently dropped 7S7F and was what made the citrulline contrast look clean. The
citrulline ratios (1.21, 1.70) sit *inside* the phospho range. 7S7F is also the
only non-`EPRSPSHSM` peptide in cf1, so sequence context is the more likely
driver than chemistry — untested.

**5. No directional preference is detectable at this n**, which is a weaker
statement than "there is none". Every counting rule gives a different answer,
which is itself the finding:

```
  one row per record, first family       n=10  toward=5   away=5   median +0.022
  one row per record, last family        n=10  toward=6   away=4   median +0.057
  one row per record, families averaged  n=10  toward=6   away=4   median +0.035
  one row per distinct INPUT             n=8   toward=5   away=3   median +0.035
  sign-stable rows only                  n=10  toward=5   away=5   median -0.053
  distinct INPUT and sign-stable         n=5   toward=3   away=2   median +0.084
```

A sign test at n=10 with 5/5 gives p = 1.0 and a 95% Wilson CI on p(toward) of
about [0.24, 0.76] — these data cannot exclude a model that goes the right way
three times in four, nor one that goes the wrong way three times in four. At
this n only a near-total directional preference is detectable: a perfect split
needs n ≥ 6 to clear p = 0.05. **Do not quote a median.** It is smaller than the
seed-to-seed uncertainty of most rows and it moves with the counting rule.

## Citrulline

Still n=2, and now with less to say. 3B6S and 3DTX give mean |Δ| 0.049 Å and
response ratios 1.21 and 1.70 — inside the phospho range because 7S7F responds
at 0.99. 3B6S's sign does not survive a change of seed. **No mechanism claim is
supported**, and the "near-isosteric substitution vs four-atom addition"
explanation the first version offered is falsified by the 11-fold spread within
SEP itself.

What was checked and ruled out: the duller explanation that the CIR atoms are
dropped or mis-typed, so the mod arm is secretly the nomod arm. It is not. From
`3b6s_mod` seed_1 sample_0, chain C residue 5: CIR with 11 atoms and genuine
urea geometry (C7=O7 at 1.215 Å), against ARG's symmetric 1.32/1.33 Å
guanidinium in the nomod arm. SEP is built correctly too (OG–P 1.618 Å, P–O1P
1.509 Å). Worth noting for future work: the CCD free-amino-acid naming gives CIR
atoms `C3 C4 C5 N6 C7 O7 N8` and **no CB**, which is harmless to a CA-only
analysis and will silently break any side-chain or CB-based one.

The test that would separate charge from sterics is Arg→Gln (same charge
deletion, smaller side chain) against Arg→Lys (charge kept). `cir5` has three
more records waiting on heavy-chain alignments.

## Provenance, stated properly

The first version's header said "LS6 job 3667148, COMPLETED, exit 0:0, 270
structures, 0 ERR files". All true, and it covers only 9 of the 17 rows.

| arm | job | state |
|---|---|---|
| cf0_msa, cf1_msa | 3667148 | COMPLETED, exit 0:0, 270 structures, 0 ERR |
| epr_msa | 3666778 | COMPLETED rc=0; 8 **stale** ERR files remain from an earlier failed attempt at the same jobs |
| zhao_msa | 3665228 | **exited 1:0** — the zhao leg returned rc=0 with 120 structures and full MSA depth, but the job as a whole failed |

7CIR's zhao value — the single number that decided the old 5/5 vs 6/4 headline —
comes from the job that exited non-zero. The zhao data itself is sound, and all
three runs were checked free of Mol-1's `MSA query/size mismatch ... falling
back to query only` degradation (job 3665228 emitted that warning 48 times on an
*earlier* attempt; these runs show 0 and full `N_msa` 12141–12424). But a header
asserting "exit 0:0, 0 ERR files" over a table half-sourced from a failed job is
exactly the kind of thing that gets found by someone else at the worst moment.

## The gate

```
mol1  cf0_msa  150  0.19  0.13
mol1  cf1_msa  120  0.36  0.31
mol1  epr        0     -     -   <- NO SCORABLE STRUCTURES (0 file(s) found)
mol1  epr_msa  120  0.39  0.32
mol1  zhao       0     -     -   <- NO SCORABLE STRUCTURES (0 file(s) found)
mol1  zhao_msa 120  0.21  0.16
GATE PASSED: worst median frame fit 0.39 A (over the arms that scored)
```

n = 150/120/120/120 is exactly 5/4/4/4 records × 2 arms × 3 seeds × 5 samples,
so nothing was dropped, and every structure matches 180/180 CA.

**The comparison to Boltz-1 was flattered.** The first version said "against a
measured ~0.8 Å baseline". `--validate` actually gives 0.27–0.79 Å across nine
arms, and the unmodified scaffold is **0.27**. 0.8 Å is Boltz-1's *worst* arms.
Mol-1's 0.19–0.39 Å is comparable to Boltz-1's best, not three times better.

**And a good frame fit does not certify the peptide.** `7ciq_mod` fits the frame
at 0.295 Å with a peptide 2.68 Å out of place; `7cir_mod` fits at 0.203 Å with a
peptide 2.93 Å out. The gate is CA-only and α1/α2-only: no side chains, no α3,
no β2m, no check that the modified residue exists or has sane geometry. A model
that built SEP with the phosphate pointing into the protein would pass at
0.19 Å. It also cannot see Mol-1's single-sequence fallback, because
single-sequence Mol-1 still folds the groove — that has to be checked in the
log, and was.

Three silent-drop paths remain in the gate (`except Exception: continue`,
`if key not in sel: continue`, `if len(pm) < 150: continue`) with nothing
asserting that `n` equals what was submitted. Here `n` is right, so no harm
done, but a script whose stated purpose is removing silent passes should not
have them. Logged as the next fix.

## Reproduce

```
python3 -I scripts/fold_fit_gate.py --validate          # check the gate itself
python3 -I scripts/fold_fit_gate.py --root runs/mol1    # then the arms
python3 -I scripts/protenix_score.py  --root runs/mol1  # unsigned response
python3 -I scripts/mod_direction.py   --root runs/mol1  # signed, with the
                                                        # counting rules and
                                                        # the deposit spread
```
