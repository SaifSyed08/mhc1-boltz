# The phosphate: where the model puts it, and whether it matters

Run 2026-12-07. Both sections are free computations on coordinates already on
disk since 2026-11-30. Both were proposed by an independent hypothesis agent and
then reimplemented and verified here from scratch; every number below is from
this machine's own run, not the agent's.

Groove frame throughout: MHC heavy-chain CA superposed, peptide compared where
it sits. No peptide is superposed on another peptide.

---

## 1. The model places phosphopeptide backbones well and their phosphates badly

`pep_rmsd` scores CA atoms only, and modified residues are atom-tokenized and so
contribute no CA token (see `RESULT_basin_collapse.md` §1b). That hides the
thing the project is about. Recomputing from the dumps with four atom sets, mean
over 3 samples:

| ckpt | record | CA | all peptide heavy | modified-residue atoms | P atom only |
|---|---|---|---|---|---|
| conf_pre | 7CIQ *(no modification -- control)* | 1.81 | 2.32 | – | – |
| conf_pre | 7CIR (P4 SEP) | 1.88 | 2.43 | 1.85 | 1.23 |
| conf_pre | 7CIS (P4+P6 SEP) | 0.64 | 1.38 | 1.64 | 1.35 |
| conf_pre | **7DYN (P4+P6 SEP)** | **0.86** | 2.35 | 2.48 | **2.57** |
| conf_abrupt1 | 7CIQ *(control)* | 2.47 | 3.28 | – | – |
| conf_abrupt1 | 7CIR | 2.32 | 2.43 | 1.72 | 1.46 |
| conf_abrupt1 | **7CIS** | **0.95** | 2.57 | 4.97 | **6.47** |
| conf_abrupt1 | 7DYN | 0.65 | 2.11 | 2.24 | 2.27 |

The P-atom column is naming-robust: phosphorus is one atom, so no O1P/O2P/O3P
permutation ambiguity.

> **SCOPE LIMIT, added after job 3654438.** This section's severe figures are
> **specific to RRFSRSPIRR and do not generalise.** In the 7-record EPR family
> the unmodified controls inflate CA -> all-heavy by 1.35-1.68x and the modified
> records by 1.31-1.81x -- ~~the same range~~ (**WITHDRAWN**: two unmodified
> controls do not establish a range, and `scripts/claim_checks.py` refuses the
> comparison outright) -- with P/S atoms at **0.92-2.16 A** (corrected from
> 0.92-1.91, which omitted the fine-tune rows),
> comparable to the CA error rather than multiples of it. Two families, two
> behaviours. Quote 2.57 A for those records -- **not 6.47, which is retracted
> below as sampling noise** -- and not as a property of the
> model. See `RESULT_epr_family.md` section 5.

**7CIQ is the built-in control** for how much RMSD generically inflates going
from CA to all heavy atoms, since it carries no modification: **1.28x**
(2.32/1.81). 7DYN's inflation is **2.73x**. So the inflation is not generic
side-chain slop; it is specific to the modified residue.

**This retracts a claim this project has been making.**
`RESULT_basin_collapse.md` §2 quotes `pred(7DYN) vs truth(7DYN) 0.86 A` as the
reassuring counterpoint to the basin story -- the one record the model gets
right. It does not get it right. Its phosphorus is **2.57 A** out of position.
0.86 A is a statement about eight alpha carbons, and the two it omits are P4 and
P6.

**RETRACTED: "fine-tuning moves 7CIS's phosphorus from 1.35 to 6.47 A".** That
was noise, not an effect. The phosphorus position is essentially unconstrained
and a 3-sample mean from one run carries no signal:

```
  epr_pre_a 7cis  P-atom per diffusion sample: [3.93, 1.83, 6.55]  range 4.72 A
  epr_ft_a  7cis  P-atom per diffusion sample: [3.49, 6.52, 2.93]  range 3.59 A
```

Across independent runs of the *same* checkpoints the same quantity moves 1.35 ->
4.10 A (pretrained) and 6.47 -> 4.32 A (fine-tune), i.e. a same-config spread of
2.2-2.8 A. In the seeded matched-settings run the pretrained-to-fine-tune change
is **4.10 -> 4.32 = +0.22 A**. No pretrained-vs-fine-tune difference in phosphate
placement is resolvable at 3 samples. Quote 7DYN's phosphorus as **2.3-3.2 A
across runs**, and drop 6.47 entirely.

What survives is the *ratio*, which is stable across all four dumps: modified
residue inflation 2.38-3.29x against the 7CIQ control's 1.24-1.36x. The model
places these backbones better than their phosphate groups. The specific deltas
do not survive.

Note the dumps **do** contain coordinates for every SEP atom, CA included. The
exclusion is a token-level artifact in the metric, not missing data.

### 1b. CORRECTION: the exclusion is cosmetic. CA-only scoring is the defect.

`pep_rmsd_all` -- the same metric with modified residues included, selecting CA
by atom name -- is **already implemented** in `src/peptide_rmsd.py` and already
logged by five finished 99-record evals (`pre_mr`, `abrupt_mr`, `taper_mr`,
`pre_min`, `ft_min`). It did not need building. Across all 13 validation records
that carry a modified residue:

| ckpt | n | mean change | median change | max |
|---|---|---|---|---|
| pre_mr | 13 | +0.016 A | **-0.002 A** | +0.349 |
| abrupt_mr | 13 | +0.010 A | **-0.011 A** | +0.311 |
| taper_mr | 13 | +0.013 A | **-0.005 A** | +0.350 |
| pre_min | 13 | +0.017 A | **+0.005 A** | +0.307 |
| ft_min | 13 | -0.008 A | **+0.004 A** | +0.082 |

Sanity check passed: all 86 unmodified records give `pep_rmsd_all == pep_rmsd`
to 0.00e+00, and the implementation's containment guard (`pep_all_reason`)
fired on **zero** of 99 records in every run.

**Putting the excluded alpha carbons back changes nothing** -- median 0.000 A.
Only 7CIS moves materially (+0.35). So the earlier framing in this project, that
`pep_rmsd` "silently drops the residues that are the subject", is true as a
description of the code and **nearly inconsequential as a measurement**: the
model places the phospho residue's *backbone* about as well as it places the
rest of the peptide.

The two results are consistent and together they are sharper than either alone.
The model gets the modified residue's **backbone** right and its **phosphate
group** wrong by 2.3-6.5 A. A CA metric cannot see that -- not because it drops
modified residues, but because **it is a CA metric**. Adding `pep_rmsd_all` does
not rescue the phospho story and no CA-based metric will. What is needed is an
all-atom or functional-group term: `pep_rmsd_mod_atoms`, or simply the P atom.

Consequence for the program: the metric-exclusion finding should be one sentence,
not a section, and it is **not** a defect worth reporting to Ernest. The P-atom
displacement in §1 is the finding.

## 2. In the best-resolved phospho family, the phosphate does not select the conformer

This is the one that should change the program.

**The family.** Peptide `EPRSPSHSM` (MLL cleavage product N320), **7 validation
records**, all HLA-B*07: heavy chain **fully sequence-identical** across all
seven (275 residues), b2m 100, peptide 9 residues, and exactly three protein
entities each -- **no TCR anywhere**. So the model input differs *only* in the
chemistry at P4, and there are four chemistries:

| record | P4 |
|---|---|
| 7RZD, 7S8F | SER |
| 7RZJ, 7S8A, 7S8E | SEP (phosphoserine) |
| 7S79 | E7P (phosphonate analogue) |
| 7S7D | OSE (O-sulfo-serine) |

That is a better controlled system than RRFSRSPIRR on every axis: 7 records
against 3, one groove rather than a comparison across phospho states of one
peptide, and a chemical series rather than a single on/off.

**Deposited peptide CA RMSD, groove frame (275 shared MHC CA):**

```
             7rzd   7s8f   7rzj   7s79   7s7d   7s8a   7s8e
              SER    SER    SEP    E7P    OSE    SEP    SEP
 7rzd SER      --   0.75   0.10   0.10   0.14   0.86   0.80
 7s8f SER    0.75     --   0.76   0.77   0.77   0.23   0.08
 7rzj SEP    0.10   0.76     --   0.09   0.13   0.87   0.81
 7s79 E7P    0.10   0.77   0.09     --   0.12   0.89   0.82
 7s7d OSE    0.14   0.77   0.13   0.12     --   0.87   0.82
 7s8a SEP    0.86   0.23   0.87   0.89   0.87     --   0.22
 7s8e SEP    0.80   0.08   0.81   0.82   0.82   0.22     --
```

Two conformers, **0.81 A apart on average** (min 0.75), and the split does not
follow the chemistry:

- cluster **A** = {7RZD **SER**, 7RZJ **SEP**, 7S79 **E7P**, 7S7D **OSE**} --
  all four chemistries -- within-cluster mean **0.11 A**
- cluster **B** = {7S8F **SER**, 7S8A **SEP**, 7S8E **SEP**} -- within-cluster
  mean **0.17 A**

Concretely: a SER and a SEP sit **0.10 A** apart (7RZD/7RZJ). Two SERs sit
**0.75 A** apart (7RZD/7S8F). Two SEPs sit **0.87 A** apart (7RZJ/7S8A).

**Phosphorylating P4 does not move this peptide. Something else moves it by
0.8 A, and 0.8 A is the size of the model's entire error budget** (top-1 median
0.67-1.14 A depending on checkpoint).

### Why this matters more than any model result here

The project's phospho program rests on an unstated premise: that the phosphate
*should* change the peptide conformation, so a model that does not move is
wrong. In the best-resolved phospho family available, **that premise is false** --
and this is a fact about crystal structures, with no model involved.

It does not overturn the RRFSRSPIRR observation: there, 7CIR and 7DYN differ at
P6 alone and their peptides are 2.55 A apart, so in *that* family the
modification does track a large conformational difference. The two families
disagree, which is what `RESULT_triage.md` §8 already warned about in different
words: "Three families, three behaviours. Any sentence that turns this into a
mechanism is one peptide dressed up as a rule."

So the honest claim is narrower and more interesting than the one we had:
**whether a phosphate selects a peptide conformer is family-dependent, and in
the best-resolved case it does not.** Any statement that the model "fails to
respond to the phosphate" needs the crystal control first -- does the phosphate
do anything here? -- and for P4 in HLA-B*07 the answer is no.

### What is not yet established

- **The A/B split is unexplained.** It is not P4 chemistry. Candidates not yet
  checked: crystal form and packing, resolution, a second site differing between
  the deposits, or a genuine two-state equilibrium the deposits sample. Until
  one is identified, "something else moves it by 0.8 A" is a description.
- **No model predictions exist for this family's coordinates.** Six of the seven
  records have never been dumped. The metrics-only comparison is confounded:
  SER records are scored on 9 CA and modified ones on 8, so any A-vs-B contrast
  in `pep_rmsd` is partly an atom-count contrast. Coordinates settle it and the
  dump is cheap -- it should ride on the next eval.
- Resolution and real-space fit statistics per record are not yet pulled in, so
  "best-resolved" rests on the family being reported with rscc ~0.93-0.95 rather
  than on a check done here.

## What to do with this

1. **Dump coordinates for all 7 EPR records** on the next eval, with
   `STRUCTURE_DUMP_IDS`. Then ask the question properly: does the model put every
   one of the seven in the same place, and is that place A or B? That is the
   generalisation test the project needs, with n=7 in one groove instead of n=3
   across phospho states.
2. **Add `pep_rmsd_mod`** alongside `pep_rmsd_all`, so §1's effect is visible
   set-wide rather than on four hand-dumped records.
3. **Identify what separates A from B** before building anything on this family.
4. Stop quoting `7DYN 0.86 A` as a success.

## Closed as uninformative

The minority-MHC-cluster experiment (job 3653338, 38 min on an A100) is done and
the answer is that the question was void twice over. Its premise -- a groove
prior from 876 same-cluster training examples -- was retracted in
`RESULT_dataset_structure.md` §1 when `cluster_id` turned out to pool all class
I. And the test family is vacuous regardless: **7RTD and 7RTR's deposited
peptides are 0.287 A apart**, below coordinate error, so there is no conformer
choice to get right. Both predictions do land nearest their own structure (2/2,
0.40 A each) but that is not evidence of anything.

The lesson, which generalises: **check the deposited spread before dumping
coordinates.** A family whose crystals agree cannot discriminate any hypothesis
about conformer selection. `RESULT_triage.md` §8 learned this the expensive way
once already, and this is the second time.


## Section 2 correction (2026-12-08, second audit)

"Resolution unexcluded" as an explanation for the EPR A/B split should read
**"resolution does not separate A from B"**: cluster A spans 1.53-1.82 A and
cluster B 1.60-2.10 A. The two sub-1.6 A structures are both in A, but the
ranges overlap and the split is not a resolution artefact.

The split is at **P6**, not P4. Deposited 7RZD (A) into 7S8F (B), per-residue
CA deviation: `0.06 0.04 0.16 0.27 0.25 2.17 0.40 0.04 0.06`. At P4 the A-vs-B
mean is 0.202 A against within-A 0.133 and within-B 0.173, so P4 carries no A/B
information, and dropping the P4 CA leaves every basin call unchanged. See
`reports/RESULT_epr_family.md` §8.
