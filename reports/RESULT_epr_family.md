# The EPR family: one conformation from pretrained, a wrong rule from the fine-tune

Job 3654438, 2026-12-08. Four arms, `data.max_seqs=1`,
`val_binder_pocket_conditioned_prop=0.0`, `BOLTZ_SEED=20261208`, 3 diffusion
samples, 21 records dumped. Settings are echoed in `logs/eval99.3654438.out`,
so this run's configuration is verifiable rather than inferred.

Groove frame throughout: MHC heavy-chain CA superposed, peptide CA compared
where they sit, with explicit residue correspondence.

> **FRAME WARNING, added after the second audit (section 8).** "Groove frame" is
> not one thing in this report. Section 1's metric superposes the **180**
> alpha1/alpha2 residues (`src/peptide_rmsd.py`, `GROOVE_RESIDUES = 180`;
> confirmed in the logged rows as `n_groove_ca=180, hc_len=275`). Sections 3, 4
> and 5 superpose **all 275** heavy-chain CA, which was never declared. The two
> differ by up to 0.3 A on this family -- 7RZD pretrained against its own
> deposit is 0.80 A at 275 CA and **0.490 A** at 180 CA -- which is larger than
> several effects discussed below. Until sections 3-5 are recomputed in one
> declared frame, treat every number in them as carrying a +/-0.3 A frame
> ambiguity, and see section 8 for the one conclusion this reverses.

## 0. The protocol is now deterministic

Two independent runs of each checkpoint, same seed:

| checkpoint | exact matches | per-record median \|delta\| | max \|delta\| |
|---|---|---|---|
| pretrained | **99/99** | 0.0000 A | 0.0000 A |
| fine-tune | **99/99** | 0.0000 A | 0.0000 A |

Previously, unseeded: per-record median \|delta\| **0.162 A**, max **4.211 A**
(`RESULT_run_to_run.md`).

**Read this as reproducibility, not low variance.** Re-running the *same seed* is
bit-identical -- verified independently down to md5-identical `coords.npz` dumps
between the a and b arms, and four distinct validation passes in the job log. It
does NOT mean the sampler has low variance. Independent runs of the same
checkpoint at a different seed still differ by a per-record median **0.171 A**
(pretrained) and **0.081 A** (fine-tune), and the within-record spread across 3
diffusion samples in this family is 0.26-0.63 A -- comparable to the 0.81 A
deposited A/B separation that sections 3 and 4 rest on. The paired comparison in
section 1 is clean because both arms share one seed; the sampling variance itself
has not gone away.

## 1. Matched-depth comparison, now clean

Both arms query-only (`max_seqs=1`), pocket-free, same seed. Negative = fine-tune
better. Peptide as the resampling unit, 20000 bootstrap draws.

| record set | records / peptides | per-record median | clustered median | bootstrap 95% CI |
|---|---|---|---|---|
| all 99 | 99 / 69 | -0.234 (75/99, p=2.8e-07) | **-0.262** (53/69, p=9.1e-06) | **[-0.557, -0.120]** |
| held-out | 69 / 50 | -0.192 (52/69, p=2.9e-05) | **-0.253** (39/50, p=9e-05) | **[-0.405, -0.077]** |
| clean held-out | **50 / 41** | **-0.213** (37/50, p=0.00094) | **-0.248** (31/41, p=0.0015) | **[-0.561, -0.044]** |

> **CORRECTED by the second audit (section 8).** The first version of this table
> mixed two clusterings: the peptide-count column had been hand-edited to the
> corrected 69 while the medians and fractions were left at the buggy 70-cluster
> values, and the clean-held-out row read "51 / 41", a combination neither
> clustering produces (buggy gives 51/42, corrected gives 50/41). The cause is
> that **7S8A is in `subset30`**, so once E7P is normalised to its parent SER,
> 7S79's peptide becomes identical to 7S8A's and 7S79 is itself
> selection-leaked. The clean filter removes **19** held-out records, not 18.
> Every figure above is the corrected-clustering value.
>
> **Estimand mismatch, still present, direction favourable.** The point estimate
> is the clustered median (median of per-peptide means); the CI is a percentile
> CI for the *pooled-record* median. Bootstrapping the statistic actually
> printed gives **[-0.781, -0.109]** on the corrected clean held-out row --
> wider, but with an upper bound 2.5x further from zero. So section 7's "not a
> comfortable margin" caveat was an artifact of quoting the wrong CI.

Medians: pretrained 1.1463 A, fine-tune 0.7811 A.

All three CIs exclude zero, and on the corrected clean held-out set the upper
bound is -0.044 across all 8 bootstrap seeds. The earlier wording -- "with every
selection-leaked peptide removed" -- was false of the clustering the table
actually used, because 7S79 was still in it; it is true of the corrected row
above. **Do not confuse this with the headline
claim.** This is fine-tune vs pretrained *at matched alignment depth*, i.e. with
pretrained also denied its MSA. The separate and weaker claim -- that the
fine-tune *matches pretrained using its full 2048-row MSA* -- is the one whose
clustered CI contains zero (`reports/ls6/RESULT_triage.md`). Both are true; they
are different comparisons and must not be swapped.

This also closes the open provenance item: the matched-depth result no longer
rests on an unverified assumption about `data.max_seqs`, because the setting is
in the log.

## 2. The family

Peptide `EPRSPSHSM` (MLL cleavage product N320), 7 validation records, all
HLA-B*07. Heavy chain **fully sequence-identical** across all seven (275 res),
b2m 100, 9-residue peptide, exactly three protein entities each, **no TCR**. The
model input differs *only* in the chemistry at P4, across four chemistries.

Deposited structures form two conformers **0.81 A apart** (within-A 0.11,
within-B 0.17), and the split is **not** chemistry:

- cluster **A** = 7RZD **SER**, 7RZJ **SEP**, 7S79 **E7P**, 7S7D **OSE**
- cluster **B** = 7S8F **SER**, 7S8A **SEP**, 7S8E **SEP**

See `RESULT_phosphate_placement.md` §2 for the deposited matrix.

## 3. Pretrained emits one conformation, and chemistry does nothing

Predicted vs deposited, mean over 3 samples, A. The `nearest` column is
authoritative; the in-table asterisks are misplaced, ignore them. Verified
independently: the cluster-A preference is **21/21 per diffusion sample at 275
heavy-chain CA, 20/21 in the 180-residue groove frame** (7RZJ's sample 1 prefers
B by 0.02 A). Either way it does not depend on sample averaging. The
sample-mean conclusion -- all seven prefer A -- holds in both frames, and also
holds with the P4 CA dropped entirely.

```
  pred           7rzd   7s8f   7rzj   7s79   7s7d   7s8a   7s8e   nearest
                  SER    SER    SEP    E7P    OSE    SEP    SEP
  7rzd   SER  *  0.80   1.29   0.83   0.81   0.87   1.41   1.33   7rzd
  7s8f   SER  *  0.68   1.08   0.72   0.70   0.73   1.21   1.13   7rzd
  7rzj   SEP  *  0.73   1.09   0.78   0.75   0.81   1.22   1.13   7rzd
  7s79   E7P     0.67   1.11   0.69*  0.66   0.73   1.23   1.15   7s79
  7s7d   OSE  *  0.62   1.08   0.65   0.62   0.69   1.20   1.12   7rzd
  7s8a   SEP  *  0.66   1.20   0.69   0.66   0.70   1.32   1.24   7rzd
  7s8e   SEP  *  0.66   1.20   0.69   0.66   0.70   1.31   1.24   7rzd
```

**All 7 predictions prefer cluster A** (mean distance to A 0.65-0.83, to B
1.13-1.34). The three records whose deposited structure is in cluster B --
7S8F, 7S8A, 7S8E -- are all predicted as A, so the model is wrong about which
conformer for 3 of 7. The rows are nearly identical to one another: swapping SER
for phosphoserine, for a phosphonate, or for a sulfate moves the output by
hundredths of an angstrom.

**This is the generalisation the project lacked.** One conformation per peptide
sequence now rests on n=7 in a second, independent family, in a single groove,
with the input differing only in chemistry -- rather than on n=3 across phospho
states of RRFSRSPIRR. And because the groove is identical across all seven,
"the model cannot distinguish information it was never given" does not apply
here: the chemistry at P4 *is* given, in the input, four different ways, and the
output does not move.

## 4. Fine-tuning creates a chemistry rule the crystals do not support

The fine-tune does respond to the chemistry -- and gets the rule wrong.

| record | P4 | deposited cluster | fine-tune prefers | mean to A | mean to B |
|---|---|---|---|---|---|
| 7RZD | SER | **A** | **B** | 0.86 | 0.81 |
| 7S8F | SER | B | B | 0.86 | 0.66 |
| 7RZJ | SEP | A | A | 0.71 | 1.10 |
| 7S79 | E7P | A | A | 0.65 | 1.01 |
| 7S7D | OSE | A | A | 0.71 | 1.06 |
| 7S8A | SEP | **B** | **A** | 0.70 | 1.13 |
| 7S8E | SEP | **B** | **A** | 0.71 | 1.14 |

**WEAKENED AFTER AUDIT. The rule as stated is n=1-2, not a rule over 7.**

- **"modified -> A" is not something the fine-tune learned.** Pretrained already
  predicts A for all five modified records (section 3); the fine-tune left them
  where they were.
- **"unmodified -> B" rests on one solid record plus one that is not
  resolvable.** 7S8F is decisive (cluster B in all 3 samples, gap +0.20 A at 275
  CA and +0.46 A at 180 CA). **7RZD's basin call is frame-dependent and cannot
  be settled from this run.** At 275 heavy-chain CA the gap is +0.05 A with
  per-sample calls A, B, A; in the 180-residue groove frame the metric itself
  uses, the gap is **+0.33 A with per-sample calls B, B, B**. The frame
  disagreement (0.3 A) is larger than the effect, so neither "prefers A" nor
  "prefers B" is supportable.

> **CORRECTED by the second audit.** The previous version of this bullet said
> 7RZD's gap was 0.05 A "and 2 of its 3 samples still prefer A", and presented
> that as a weakening of an earlier overclaim. Both the 0.05 A and the A,B,A are
> correct **at 275 CA only**, which is not the frame this report declares. The
> correction was therefore itself an artifact of an undeclared frame choice, and
> the opposite frame gives the opposite answer. This is the one place where a
> post-audit correction in this repo introduced a new error.

Honest statement: *the fine-tune moved one of the two unmodified records (7S8F)
decisively into cluster B and left the five modified records in cluster A where
pretrained already put them; the second unmodified record's call is
frame-dependent and unresolved.*

What survives: the deposits genuinely do not support any chemistry-to-conformer
rule (cluster A contains a SER, cluster B contains two SEPs), so whatever the
fine-tune keys on, such a mapping is not present in the data to be learned.

This is visible in the per-record metric and explains a direction flip: 7S8F
(deposited B, now predicted B) improves 1.08 -> 0.61 A, while 7RZD (deposited A,
now predicted B) goes 0.80 -> 0.83 A. The aggregate improvement in section 1 is
real, and in this family part of it comes from a spurious rule that happens to
pay off more often than it costs.

So the mechanism question changes shape. Pretrained is **unresponsive** to the
modification. The fine-tune is **responsive but miscalibrated**. "Inadequate
chemical conditioning" describes pretrained; it does not describe the fine-tune,
which conditions on the chemistry strongly enough to switch basins on it.

## 5. Severe phosphate misplacement does NOT generalise

`RESULT_phosphate_placement.md` §1 found 7DYN's phosphorus 2.57 A out. In this
family it does not happen.

> **CORRECTED.** This section used to open with "and 7CIS's at 6.47 A after
> fine-tuning". That figure was retracted as sampling noise in
> `RESULT_phosphate_placement.md` §1 on the same day this report was written,
> and re-asserting it here was a flat contradiction inside one repo. In the
> seeded matched-settings run 7CIS's P atom is 4.10 A (pretrained) and 4.32 A
> (fine-tune). **Never quote 6.47.**

| ckpt | record | P4 | CA | all heavy | inflation | mod atoms | P/S atom |
|---|---|---|---|---|---|---|---|
| pre | 7RZD | SER *(control)* | 0.80 | 1.34 | 1.68x | – | – |
| pre | 7S8F | SER *(control)* | 1.08 | 1.46 | 1.35x | – | – |
| pre | 7RZJ | SEP | 0.78 | 1.30 | 1.67x | 1.87 | **1.91** |
| pre | 7S79 | E7P | 0.66 | 1.01 | 1.53x | 0.87 | **0.92** |
| pre | 7S7D | OSE | 0.69 | 1.25 | 1.81x | 1.60 | **1.34** |
| pre | 7S8A | SEP | 1.32 | 1.77 | 1.34x | 1.64 | **1.71** |
| pre | 7S8E | SEP | 1.24 | 1.62 | 1.31x | 1.81 | **1.72** |
| ft | 7RZJ | SEP | 0.71 | 1.23 | 1.73x | 1.79 | 2.16 |
| ft | 7S79 | E7P | 0.63 | 1.11 | 1.76x | 1.38 | 1.20 |

~~The unmodified controls inflate CA -> all-heavy by 1.35-1.68x; the modified
records inflate by 1.31-1.81x. Those are the same range.~~ **WITHDRAWN** --
`scripts/claim_checks.py::check_comparable` refuses it outright: "unmodified
controls has 2 records, modified records has 5, and they are not the same set."
Two records do not establish a range.

P/S atoms sit at **0.92-2.16 A** across both arms (the first version said
0.92-1.91, which omitted the fine-tune rows), and per diffusion sample the range
is 0.65-2.47 A. Still comparable to the CA error rather than multiples of it.

So the honest scope of §1 is narrower than it was written: **severe phosphate
misplacement is specific to RRFSRSPIRR, not a general property of the model.**

**The defensible version of that argument is not the one above.** Within the
*same* seeded run, at the same settings and the same seed, EPR P/S displacement
is **0.92-2.16 A** and RRFSRSPIRR's is **2.30-4.32 A** -- non-overlapping
ranges, same protocol, no cross-run comparison. That is the argument to make.
Note also that the P-to-CA *ratio* does **not** separate the families: fine-tune
7RZJ is 2.16/0.71 = 3.03x against 7DYN's 2.57/0.86 = 2.99x. The separation is in
the absolute displacement, not the inflation factor.

## 6. What is still not established

- **Why the deposited A/B split exists.** Not chemistry. Crystal form, packing,
  resolution and a genuine two-state equilibrium are all unexcluded. Until one is
  identified, the fine-tune being "wrong" about cluster membership is a statement
  about matching deposits, not necessarily about being unphysical.
- **n=2 families.** RRFSRSPIRR shows a structural phosphate effect and severe
  model error; EPR shows neither. That is suggestive and nowhere near a
  correlation.
- **The fine-tune's rule is characterised on 7 records in one groove.** Whether
  "unmodified -> one basin, modified -> another" holds elsewhere is untested; the
  13 modified-residue validation records are the place to look.
- **Three samples.** Whether the correct basin is ever generated remains open and
  needs the 100-sample run.


## 7. Audit corrections, 2026-12-08

An independent adversarial audit reproduced section 1 and section 3 cell-for-cell
and confirmed the reproducibility claim by stronger means than this report used
(md5-identical dumps, four distinct validation traces in the job log, distinct
inodes and mtimes 17 min apart). It also **replicated section 1 on a completely
different run pair** (conf_pre vs conf_abrupt1): clean held-out clustered
**-0.311**, CI **[-0.564, -0.066]**, excludes zero. So the matched-depth result is
not a seed artifact.

What it corrected:
- Section 0's "noise floor is 0.000 A" -- see the note there now.
- Section 4's chemistry rule -- weakened to n=1-2, see above.
- The peptide count: `pep()` normalises SEP to SER but not E7P, so **7S79 formed
  its own singleton cluster** and the honest counts are 69 peptides (all 99) and
  41 (clean held-out), not 70 and 42. Re-clustering correctly moves the all-99
  clustered median from -0.255 to -0.262 and leaves every CI excluding zero
  across 8 bootstrap seeds. Conclusion unaffected.
- The clean-held-out CI's upper bound sits at -0.034 to -0.044 across bootstrap
  seeds. It excludes zero every time and the independent run pair gives -0.066,
  but this is not a comfortable margin and should be quoted with that caveat.
- "Clean held-out" removes *selection* leakage (18 records sharing a peptide with
  subset30) but not *training* leakage (8 validation records have train-peptide
  homologs). Since the comparison is fine-tune vs pretrained, train overlap is the
  leakage that could manufacture the fine-tune's advantage. Mitigating: this run
  uses `last.ckpt`, not a selected checkpoint, so subset30 selection leakage
  arguably does not apply at all.
- Section 5's "matched inflation range" argument is not supportable on 2 controls
  whose own value moves 1.24-1.75x between runs. The defensible version is the
  direct one: **no severe phosphate displacement occurs in the EPR family, P/S
  atoms 0.92-2.16 A across both arms, comparable to the CA error.** The
  RRFSRSPIRR-specific conclusion is unchanged.

## 8. Second independent audit, 2026-12-08 (post-correction)

> **DO NOT PRESENT THE FLOOR RESULT AND THIS ONE AS CORROBORATING.** The clean
> held-out set used for section 1 contains **zero** EPR records, and the
> deposited-floor record set is **27% EPR** (7 of 26). The two results rest on
> disjoint evidence and neither supports the other. Earlier drafts of this
> report, and my own summaries of it, read as though they did.


The first auditor only ever saw the pre-correction version of this report. A
second, independent auditor was given the corrected version, reimplemented the
loader from scratch, and validated its own implementation three ways before
using it: the dumped `coords.npz` atom order is the valid-chain concatenation of
the deposited npz to 1e-6 A on all 7 records; it reproduces
`RESULT_phosphate_placement.md` §1 independently; and at a 180-residue
superposition it reproduces the logged `pep_rmsd_all` to 4 dp on all 14 EPR
rows. I verified its four load-bearing claims myself before applying anything.

### The premise holds

All seven EPR peptides are **9-residue polymer entities on one scaffold**,
`EPRSPSHSM` (7S79 carries E7P, which has no canonical letter). Modelled chains
are 275 / 100 / 9 in every record and the heavy-chain residue names are
identical position-by-position across all seven, 0 differences over 275
residues. There is **no 7CIS-style length confound** here. "One groove, one
scaffold, four chemistries" is clean.

Two corrections to the brief I gave the auditor: **7RZC, 7S8G, 7S8H and 7S8N do
not exist in this dataset** -- I had invented them; the family is the seven
listed in section 2. And resolution does not cleanly separate the clusters
(A 1.53-1.82 A, B 1.60-2.10 A), so `RESULT_phosphate_placement.md` §2's
"resolution unexcluded" should read "resolution does not separate A from B".

### The metric blind spot does not touch this family

`reports/RESULT_metric_blind_spot.md` found that the default `pep_rmsd` drops one
CA per modified residue. The auditor established **which metric each table here
used**, by matching cell-for-cell: §3's matrix, §4's table and §5's CA column all
reproduce under a 9-CA atom-name selection and do **not** reproduce under the
8-CA version, so they already count the modified residue. §1 uses the logged
`pep_rmsd`; redoing §1 with `pep_rmsd_all` moves all-99 clustered from -0.262 to
-0.257 and leaves clean held-out at -0.248, with every CI still excluding zero in
8 of 8 seeds. Nothing here needs restating on that account.

### NEW RESULT: the A/B conformer difference is at P6, not P4

Per-residue deviation, deposited 7RZD (cluster A) superposed into 7S8F
(cluster B):

```
  position:    1      2      3      4      5      6      7      8      9
  |d| (A):  0.06   0.04   0.16   0.27   0.25   2.17   0.40   0.04   0.06
```

and 7RZD vs 7S8A: `0.16 0.13 0.09 0.25 0.27 2.49 0.35 0.26 0.34`.

At P4 alone the A-vs-B mean is **0.202 A** against within-A 0.133 and within-B
0.173 -- so **P4 carries essentially no A/B information**. Dropping the P4 CA
entirely leaves every basin call unchanged.

This matters for how the whole family is framed. "Phosphorylation at P4 does not
select the conformer" is not a surprising failure of the model; it is **what the
crystallography requires**, because the thing that distinguishes the two
conformers is two residues away.

**And it is already published, on the sister family, by the people who deposited
it.** Zhao et al., *iScience* 2022;25(4):104013 (PMC8931367, open access) is the
deposition paper for 7CIQ/7CIR/7DYN/7CIS. Read in full, verbatim:

> "Compared with peptide RR10, the phosphorylated P4-Ser residue of peptide
> Monop-RR10 **does not significantly alter the conformation at the P4 position
> or its adjacent residues**."

> "the conformational effects of this modification [P6] are **mostly observed at
> the middle portion of the peptide (P5-P8 positions)**"

> "Peptides in these four HLA-B*2705 complexes resolved in this study have
> **structurally identical directions of side-chain extension at the P1-P4
> residues**."

So we measure in HLA-B*07 / `EPRSPSHSM` the same division of labour they measure
crystallographically in HLA-B*27:05 / `RRFSRSPIRR`: **P4 does not move the
conformer, P6 does.** That is a replication across allele and peptide, which is
stronger than a within-system confirmation. Cite it in the caption rather than
waiting to be corrected with it. See `reports/LITERATURE_phospho_prediction.md`
§3 for the full set of quotes and two cautions -- notably that their claim is
about P4 *mono*phosphorylation, and they do find a P4-region effect in the
*di*phosphorylated complex, mediated by Arg62 and triggered by the P6 site.

Section 6 should no longer say the cause of the split is unestablished: it is at
P6.

### Verdicts

| claim | verdict |
|---|---|
| §0 same-seed bit-identical, 99/99 | **CONFIRMED** (md5sum identical on all 12 jsonl and all coords.npz) |
| §0 does not claim a zero noise floor | **CONFIRMED** as written |
| §0 "independent runs at a different seed differ by median 0.171 A" | **numbers CONFIRMED, label WEAKER.** conf_pre/conf_abrupt1 ran before seeding existed, so they were *unseeded* and their settings were never echoed. 0.171 is an upper bound mixing seed and settings, not seed-only noise. |
| §0 3-sample spread 0.26-0.63 A | **CONFIRMED** |
| §1 table as printed | **internally inconsistent** -- corrected above |
| §1 peptide is the resampling unit, paired, same record set | **CONFIRMED** on all three |
| §2 seven records, one groove, 0.81 A apart, within-A 0.11 / within-B 0.17 | **CONFIRMED**, frame-robust (0.815 at both 180 and 275 CA) |
| §3 all 7 prefer A, wrong for 3 of 7 | **CONFIRMED** cell-for-cell |
| §3 21 of 21 per sample | **WEAKER: 20/21** in the declared frame |
| §3 chemistry does nothing | **CONFIRMED and strengthened** |
| §4 7S8F decisively B | **CONFIRMED in both frames** |
| §4 7RZD weakening | **REFUTED as stated** -- frame-dependent |
| §4 "modified -> A" is pretrained's behaviour left alone | **CONFIRMED** |
| §4 deposits support no chemistry rule | **CONFIRMED** |
| §5 whole table | **CONFIRMED** to rounding |
| §5 P/S 0.92-1.91 | **REFUTED as printed** -- 0.92-2.16 |
| §5 "same inflation range" | **REFUTED**, `claim_checks` fires on it |
| §5 "2.57 and 6.47 stand" | **REFUTED** -- 6.47 retracted elsewhere in this repo |
| §7 replication at -0.311, CI [-0.564, -0.066] | **CONFIRMED exactly** |
| §7 "18 records share a peptide with subset30" | **WEAKER: 19** |
| §7 "8 train-peptide homologs" | **UNVERIFIABLE** -- exact peptide match gives **7**; "homolog" is undefined here. Good news it omits: `EPRSPSHSM` occurs in **zero** training records, so no §3/§4 claim carries train leakage. |

### Two things this audit found that belong to other reports

1. **The deposited floor's record set is 27% one family.** `deposited_floor.py`
   reports `EPRSPSHSM 7 7 7 same 0.39` -- so **7 of the 26 same-groove
   validation records are the EPR family**, and the 0.450 A headline mean is a
   quarter driven by one peptide. `RESULT_deposited_floor.md`'s "not a random
   subset" caveat does not currently say this.
2. **The clean held-out set contains zero EPR records** (7S8A by subset30
   membership, the other six by the peptide filter). So §1's clean row and
   §3-5's family result are **disjoint evidence**. This report reads as though
   they reinforce each other; they do not.

### Unreconstructable, flagged for its own look

`reports/RESULT_run_to_run.md` line 60 states "72 peptide clusters over 99
records". The auditor could reproduce 70 (raw entity sequences, chain-corrected,
and X->"?" all give 70) and 69 (X->parent, correct), but **not 72 under any
scheme**. That report's peptide-clustered bootstrap and every CI it quotes rest
on a clustering nobody can now reconstruct. Treat its CIs as unverified until
that is resolved.

### Two gaps in `scripts/claim_checks.py`, now filled

The auditor used the checker as instructed and reported where it is blind. Both
gaps are exactly the errors above, and both are now implemented:

1. No check that the **n printed in a table row** matches the n the aggregate in
   that row was computed over. That is the "99 / 69" beside "53/70" error, and
   `check_comparable` cannot see it because it keys on record ids, not on a
   printed count.
2. No check that a **point estimate and its CI are statistics of the same
   estimand** -- a clustered median quoted with a pooled-record-median CI.
