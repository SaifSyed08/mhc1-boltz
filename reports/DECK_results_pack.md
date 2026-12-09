# Deck results pack: every presentable claim, with its qualifier attached

Assembled 2026-12-09. **This is not the deck.** It is the content the deck draws
on, ordered by strength, written so that slotting a claim into a slide cannot
separate it from the caveat that makes it true. Ernest's three topics set the
ORDER; this file fixes the WORDING.

Rule carried from the audit discipline: **the weaker claim wins.** Where two
readings exist, the one written below is the weaker one.

---

## Tier 1 — say these, they survive everything

### 1. The model was trained on the counterexample and still gets it wrong

> Boltz-1's pretraining cutoff is 2021-09-30. 7CIQ (unphosphorylated) and 7CIR
> (phospho-Ser at P4) were both deposited 2020-07-08 — **fifteen months inside
> that window**. The model has both structures in its training data and still
> predicts them the same way.

**Why this is the strongest thing we have:** it is not a generalisation failure,
which is the easy and already-published story. It is a failure on memorised
data. Neither ConforMix nor Ramasamy et al. makes this point
(`LITERATURE_phospho_prediction.md`), so this sentence is ours even though
"models ignore phosphorylation" is not.

**Do not say** "the model has never seen phosphopeptides". It has.
**Source:** `RESULT_pretraining_cutoff.md`.

### 2. P4 phosphorylation is not supposed to select the conformer

> The A/B conformer difference in the EPR family sits at **P6** (2.17–2.49 Å),
> while P4 carries essentially none (A-vs-B 0.202 Å against within-cluster
> 0.133/0.173). Dropping the P4 CA changes no basin call. Zhao et al., *iScience*
> 2022;25(4):104013 — the deposition paper for 7CIQ/7CIR/7DYN/7CIS — report the
> same division of labour crystallographically on a different allele: *"the
> phosphorylated P4-Ser residue of peptide Monop-RR10 does not significantly
> alter the conformation at the P4 position or its adjacent residues"*, while P6's
> effects are *"mostly observed at the middle portion of the peptide (P5–P8)"*.

So "the model doesn't respond to P4" stops being a model failure and becomes what
the crystallography requires. **A caveat converted into a result with a citation.**

**Do not say** "P4 phosphorylation never matters" — their claim is about P4
*mono*phosphorylation, and they *do* find a P4-region effect in the
*di*phosphorylated complex, mediated by Arg62 and triggered by the P6 site.
**Source:** `RESULT_epr_family.md` §8, `LITERATURE_phospho_prediction.md` §3.

### 3. The model is not doing template lookup

> On 93 canonical 8–10mer records: honest retrieval 2.102 Å, the model 0.869 Å.
> The model beats nearest-neighbour retrieval by **1.233 Å**.

This kills the strongest cheap objection to the whole accuracy axis.

**Say in the same breath:** an *oracle* retrieval reaches 0.567 Å and beats every
checkpoint, with the model winning on only 18 of 93. And with 70 of 99 records
inside everyone's training window, that oracle is partly selecting donors the
model also memorised — so it is a weaker upper bound than it looks.
**Source:** `RESULT_retrieval_baseline.md`, `RESULT_pretraining_cutoff.md` §2c.

### 4. A measurable fraction of benchmark error is irreducible

> Where a peptide has multiple deposited structures, the irreducible floor is
> **0.450 Å** against a model at 0.729–0.807 Å. Roughly half the error on those
> records cannot be removed by any method.

Almost nobody quantifies this for pMHC.

**Do not present this as corroborating the fine-tuning result.** The clean
held-out set contains **zero** EPR records and the floor set is **27% EPR** (7 of
26). Disjoint evidence; neither supports the other.
**Source:** `RESULT_deposited_floor.md` §6.

---

## Tier 2 — say with the qualifier, never without

### 5. The matched-depth result — the two numbers travel as a pair

> **−0.248 Å at matched alignment depth** (clustered median, clean held-out,
> n=50 records / 41 peptides, p=0.0015), **and it matches pretrained-with-MSA.**

**The −0.25 must never appear without "at matched alignment depth".** Alone it
reads as beating upstream Boltz, which it does not. The MSA-enabled comparison is
0.03–0.08 Å, inside the 0.171 Å run-to-run spread, with two runs of the same
recipe disagreeing (b9 run1 −0.001, b9 run2 −0.081).

Honest one-liner: *an MSA-free fine-tune matches an MSA-using pretrained model,
and at matched alignment depth it is better.*

Corrected interval, after the estimand fix: **[−0.781, −0.109]**.
**Source:** `RESULT_epr_family.md` §1/§8, `RESULT_msa_enabled_baseline.md`,
`AUDIT_estimand_sweep.md`.

### 6. The gain is not memorisation

> Stratified by peptide identity to the training set, the fine-tune cuts median
> peptide error by **34–50% in every stratum with n ≥ 8** at matched depth —
> including peptides nowhere near training and grooves never seen.

**Do not say the gain is *larger* on unseen records.** The raw differences
suggest it, but dissimilar records start with larger errors; in relative terms
the high-identity stratum is the best served. The claim is **flat**, not
inverted. The 7 exact-match records are five from one deposition group;
effective n≈3, so that stratum says nothing.
**Source:** `RESULT_leakage_strata.md`.

---

## Tier 3 — the closing "what do you think" section

Per the sequencing decision: give Ernest's three topics, then close with this as
an open question rather than a reframe.

> Two results suggest the benchmark measures less model error than we assume:
> a 0.450 Å irreducible floor against a 0.729–0.807 Å model, and an oracle
> retrieval at 0.567 Å that beats every checkpoint. Separately, **70 of our 99
> validation records predate the 2021-09-30 cutoff shared by Boltz-1, AF3 and
> Protenix** — so most of what we call "held out" is held out from *our
> fine-tuning*, not from the model's knowledge.
>
> What do you think this says about what the benchmark is measuring?

That is the honest framing, it invites Dima in rather than announcing a pivot,
and Ernest already said a poster or paper is possible if we can explain what the
models miss.

---

## The language fix that applies to every slide

**"Held-out" must read "held out from fine-tuning" wherever it appears.** On 70
of 99 records the pretrained baseline has seen the structure. A reader hears
"unseen by the model", which is false. The genuinely-unseen-by-anyone set is the
**29** post-cutoff records.

Also: any peptide RMSD must state its superposition frame. The 180-residue
α1/α2 frame and the 275-residue heavy-chain frame differ by up to 0.3 Å, which
is larger than most effects here, and that ambiguity has already produced two
wrong conclusions in this project.

---

## Not ready, do not put on a slide

| item | status |
|---|---|
| best-of-N sampling-vs-scoring curve | jobs running, 4 of 10 seed-runs done. **This is Ernest's actual question.** |
| chemistry intervention (7 arms on `RRFSRSPIRR`) | queued, dependency failure fixed |
| Protenix cross-model arm | built and verified offline, blocked on cluster auth |
| Mol-1 | second, as a robustness arm; no stated training cutoff |
| AF3 | weights are a direct download now, no form; blocked on setup only |
| post-cutoff stratified gain (n=29) | script written, blocked on cluster auth |
| `RESULT_run_to_run.md` CIs | its "72 peptide clusters" is unreconstructable — treat as unverified |
