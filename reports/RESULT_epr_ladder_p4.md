# The EPR ladder: direction right, magnitude short, and the error floor measured

2026-12-11. Job 3670484 (`epr7_dump`), 10 diffusion samples/record, pretrained
Boltz-1 v1.0.0, no restraints. Burial scored by `pred_sasa.py` at **position 4**.

> **CONDITION THIS RESULT DEPENDS ON, added after the fact.** This run had
> `BOLTZ_PARENT_TYPING` **unset, i.e. off**, which the first version of this
> report failed to state. Every modified residue here therefore reached the
> model typed as **UNK (res_type 22)**: `SEP`, `E7P` and `OSE` are all 22, so
> phosphoserine, phosphonate and sulfo-analogue were *the same residue identity*
> as far as the model was concerned, distinguishable only by their per-atom CCD
> tokens. Two consequences. (1) The ~55% magnitude capture below was achieved
> **without** the model being told the residue is a serine derivative, so that
> signal comes from atom-level chemistry, not residue identity -- a stronger
> statement than the one I originally wrote. (2) This is a typing-OFF
> measurement and must never be quoted as Boltz-1's best achievable, nor
> compared against any typing-on number as though the runs were matched.
>
> Noted because Saif asked whether the position-6 serines were an artefact of
> our own parent-typing fix. They are not -- 7RZJ carries `4:SEP/t22` and
> `6:SER/t17` in the same chain, so names are not rewritten and the
> modification really is at position 4 -- but the question exposed that the
> governing experimental condition was missing from this file.
>
> **Parent typing cannot be tested on this code path at all.** It acts in
> `boltz-src/src/boltz/data/parse/schema.py`, i.e. at parse time, while the
> val99 eval path loads pre-processed `.npz` in which `res_type` is already
> fixed. Setting the variable on an eval job would change nothing and would
> have produced a confident null. The typing comparison requires rebuilding
> these records through the YAML/predict path.

## Why this series and not the one I invented

Earlier today I built a P6 ladder (ala6/asn6/asp6/glu6/sep6) by mutating 7DYN in
silico. It has no ground truth: nothing says what any of those structures should
look like. This series is strictly better and already existed in the validation
split.

All seven records share **one identical 9-mer scaffold, `E-P-R-x-P-S-H-S-M`**,
with the chemistry varying only at position 4:

| record | P4 | chemistry |
|---|---|---|
| 7RZD, 7S8F | SER | unmodified, **two** crystals |
| 7RZJ, 7S8A, 7S8E | SEP | phosphoserine, **three** crystals |
| 7S79 | E7P | phosphonate analogue |
| 7S7D | OSE | sulfo-analogue |

Four chemistries at one site, same sequence, with within-chemistry replicates.

**I nearly threw this away.** My chain picker selected the smallest chain by atom
count, which is solvent (GOL/CL/NA/ACT), so the first pass reported "SER at
position 6, no modifications anywhere" and I wrote that the published assignment
looked fabricated. It was not: the modification is at position 4, and position 6
is SER in every member of the scaffold, so scoring the default position 6 finds
an unmodified serine seven times and looks like a flat negative. **A ladder that
comes back perfectly flat is a reason to check the index before believing it.**

> # THE +0.44 CRYSTAL EFFECT IS ~74% SELF-OCCLUSION. DO NOT PRESENT IT.
>
> Added 2026-12-11, latest. This is the most serious defect found in this report
> and it is structural, not arithmetic.
>
> The same five crystals, scored with the target's **own phosphate excluded from
> both the probe set and the occluders** (`pser_sasa.py`, the 0.043 convention):
>
> | record | P4 | pser | pred_sasa (used below) |
> |---|---|---:|---:|
> | 7RZJ | SEP | **0.459** | 0.741 |
> | 7S8A | SEP | **0.453** | 0.800 |
> | 7S8E | SEP | **0.432** | 0.781 |
> | 7RZD | SER | 0.385 | 0.385 |
> | 7S8F | SER | 0.283 | 0.283 |
>
> **The SER rows are identical across conventions; only the SEP rows move.** SEP
> carries a phosphate that shadows its own OG; SER has nothing to shadow with. So
> the contrast is:
>
> - **+0.114** on a matched atom set (SEP mean 0.448 vs SER mean 0.334)
> - **+0.440** when the phosphate may occlude its own hydroxyl
>
> **About 74% of the headline effect (0.326 of 0.440) is the phosphate occluding
> itself, not the MHC groove burying the residue.** Per record the self-occlusion
> term is 0.282 / 0.347 / 0.349.
>
> This is not a convention preference. A self-occlusion term exists for every
> phosphorylated residue and *cannot* exist for the unmodified one, so it is
> guaranteed to inflate any SER-versus-SEP contrast. `RESULT_sasa.md` ruled in
> favour of the dump figures for **reproducing one record's number**; that ruling
> does not license using them for a **cross-chemistry contrast**, and applying it
> here was my error.
>
> **What must change.** The claim "phosphorylation buries P4 by +0.44" becomes
> "by **+0.114** on a matched atom set", and the predicted effect has to be
> rescored on the same convention before any percentage-of-magnitude figure is
> quoted. The 55% / 59% figures below are void: numerator and denominator were
> computed on a convention that favours SEP.
>
> **What survives untouched:** the **6/6 one-directional bias** (every prediction
> too exposed), which the audit already identified as the robust claim and which
> needs no effect size at all. Lead with that.
>
> ---
>
> **HEADLINE NUMBER IS PROVISIONAL, 2026-12-11 late. Batch composition is a
> confound and the effect size below has not yet been corrected for it.**
>
> Jobs 3671123/4/5 reran the three SEP records **one record per job**. Run alone
> they agree to **0.002** (0.490 / 0.492 / 0.490, per-sample values matching to
> three decimals). So:
>
> **(1) The 7RZJ anomaly is explained and 7RZJ is NOT excluded.** Its 0.97 A
> deviation from its sequence-identical partners was **batch composition**, not
> an input difference. MSA was eliminated (all seven records share the same
> heavy-chain and b2m MSA files; peptide MSAs are depth 1 throughout) and
> additive `connections` were eliminated (the guard at
> `boltz-src/src/boltz/data/tokenize/boltz.py:175-177` skips any connection whose
> atoms were masked out). Determinism in sequence therefore holds, and more
> cleanly than first claimed.
>
> **(2) But batch composition moves the observable by ~0.08-0.12.** Batched, the
> three SEP records gave 0.367 / 0.412 / 0.410; solo they give ~0.491. That is
> the same magnitude as the 0.059-0.102 crystal-to-crystal spread this report
> calls a floor.
>
> **(3) And the headline comparison spans batches.** In job 3670484 the two SER
> records were batched with 7RZJ while 7S8A/7S8E sat in a different batch, so the
> SER-versus-SEP contrast below is partly a between-batch contrast. **The +0.44
> crystal effect is unaffected** -- that is measured on deposited structures --
> **but the predicted effect of +0.24 to +0.26 and the "55-59% of magnitude"
> figure are not yet trustworthy.**
>
> Jobs 3671144/5/6/7 are rerunning the remaining four records solo so that all
> seven are scored one-per-batch and the contrast is batch-free. Do not quote a
> percentage from this file until that lands. Note the solo values move *toward*
> the crystal (0.491 vs 0.78 truth, error -0.29 rather than -0.38), so the
> correction is expected to help rather than hurt -- which is not a reason to
> quote it early.

## Result

Burial: 1.0 = fully occluded, 0.0 = as exposed as the peptide alone.

| record | chem | crystal | predicted (mean of 10) | error |
|---|---|---:|---:|---:|
| 7RZD | SER | 0.385 | 0.153 | -0.232 |
| 7S8F | SER | 0.283 | 0.153 | -0.130 |
| 7RZJ | SEP | 0.741 | 0.367 | -0.374 |
| 7S8A | SEP | 0.800 | 0.412 | -0.388 |
| 7S8E | SEP | 0.781 | 0.410 | -0.371 |
| 7S7D | OSE | 0.624 | 0.318 | -0.306 |
| 7S79 | E7P | -- | NOT SCORED | -- |

### 1. The chemistry effect is real in the crystals
SER mean 0.334 -> SEP mean 0.774: phosphorylation **buries** P4 by **+0.44**.

### 2. The model gets the sign right and the size wrong
Predicted SER 0.153 -> SEP 0.396: **+0.24**, about **55%** of the crystal effect.
It is not blind to the phosphate -- a useful correction to any claim that Boltz-1
ignores PTM chemistry outright -- but it under-reads it by roughly half, and it
is too exposed in **all six** scorable records. The bias is one-directional, not
scatter.

### 3. The error floor, measured rather than assumed
The two SER crystals differ from each other by **0.102** and the three SEP
crystals span **0.059**. That spread is irreducible for any sequence-only
predictor, because the model cannot know which crystal it is being compared
against -- and it demonstrably does not: the two SER records, whose crystals
differ by 0.102, both predict a mean of **0.153**, with per-sample values
0.108 / 0.175 / 0.223 and 0.108 / 0.176 / 0.223.

**Corrected:** the first version of this report called those "identical to three
decimals, per sample". They are not -- 0.175 against 0.176 -- and I had misread
the digit. The predictions are *near*-identical, not bit-identical, which is
what the dumps say too: distinct md5s and coordinates differing in the second
decimal. The argument does not need bit-identity, only that the model's two
predictions agree far more closely with each other (0.001 in the mean) than the
two crystals do with each other (0.102), which is what rules out crystal choice
as an explanation for the error.

So the comparison that matters is error vs floor: errors are **0.13-0.39**
against a floor of **~0.10**. The shortfall is **real signal, not
crystallographic noise** -- which is exactly the objection this series is able
to answer and the invented P6 ladder never could.

## What is NOT claimed

- **E7P (7S79) was not scored.** The phosphonate replaces the ester oxygen OG
  with carbon, so the shared SER/SEP atom set `{N,CA,C,O,CB,OG}` does not exist
  in it. It needs its own atom set; it is not quietly dropped, and the
  phosphonate-vs-phosphate contrast -- the most interesting rung, since it
  separates charge from geometry -- is still open.
- **Burial is one projection.** It is not RMSD and not a pose. A model could in
  principle get burial right with the phosphate pointing the wrong way.
- **n=10 at one seed per record**, and no MSA-regime comparison.
- **WITHDRAWN caveat.** The first version said the three SEP records "are not
  identical systems despite the identical peptide; the receptor chains differ."
  The receptor chains do **not** differ: all seven records are byte-identical in
  both, chain A1 (275 res, md5 06ac7e7a44) and chain B1 (100 res, md5
  c737dfcd8b). Same allele, same beta-2 microglobulin, same 9-mer scaffold, so
  this is a cleaner series than I first described.
  What actually differs between records is **crystallization additives**: the
  deposited entries carry 4 to 11 chains of glycerol, PEG, acetate, chloride,
  sodium and sucrose, giving processed atom counts of 3175-3287. Those are real
  input tokens. In the dumps the counts collapse to just two values -- 3161 for
  both SER records and 3165 for all three SEP records -- so within a chemistry
  the scored systems match in size, and 7RZJ's 0.367 against 7S8A/7S8E's 0.410
  remains unexplained and is worth chasing: at 10 samples it is roughly 2 SEM,
  so it may be nothing.
- Nothing here is independently audited yet. The audit agent died at a usage
  limit mid-run earlier today with no findings delivered.
- **Not Boltz-1's ceiling.** Typing was off; see the banner above.

## The experiment this sets up

Run the same seven records through the YAML/predict path under the four arms the
patch already implements, and score P4 burial against these same crystals:

| arm | `BOLTZ_PARENT_TYPING` | what it changes |
|---|---|---|
| off | unset | upstream, byte for byte |
| treatment | `treatment` | SEP typed **SER** + curated atom set |
| sham | `sham` | SEP typed **TRP** -- gross mis-identity, same atom set |
| prune | `prune` | curated atom set only, identity left UNK |

`treatment` vs `prune` isolates identity from atom set; `sham` is the negative
control for "any typing at all helps". The ladder supplies two further controls
for free, because `PARENT_TYPING_REF_ATOMS` covers only SEP, TPO and PTR:
**E7P (7S79) and OSE (7S7D) are non-standard but untreated in every arm**, and
the two SER records are standard and untouched. So an arm that moves SEP burial
toward the crystal while leaving E7P, OSE and SER flat has isolated the typing
change from run-to-run drift, with no extra jobs.

Prediction, recorded before running so it cannot be fitted afterwards: if the
~0.37 under-burial of SEP is caused by frame-free UNK typing, `treatment` should
recover a substantial part of it and `sham` should not. **If `treatment` instead
drags SEP burial down toward the SER prediction of 0.153, the fix helps bond
geometry and hurts placement**, which is a real possible outcome and worth
knowing -- the 22/60 -> 1/60 peptide-bond result says nothing either way about
burial.
