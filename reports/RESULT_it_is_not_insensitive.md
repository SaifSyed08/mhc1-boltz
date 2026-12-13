# The model is NOT insensitive to phosphorylation state. Its sensitivity is the wrong SHAPE.

> **CORRECTION TO THE CORRECTION, same day.** My first retraction used a single
> hard threshold (1.20-1.45 Å) and declared every phospho arm unusable. That was
> **too harsh**: graded by severity, `sep6` and `tpo4` in the `prune` condition
> are chemically CLEAN (0/20 severe), and `sep6`'s worst deviation from a
> canonical bond is **0.079 Å -- smaller than `ala6`'s 0.125 Å**. The central
> comparison therefore stands, in `prune`. What does NOT stand is `sep4_sep6`
> (15/20 and 18/20 samples severely broken) and anything computed from it. Full
> table at the end. I am recording both the over-retraction and the original
> error rather than quietly landing on whichever answer I prefer.
>
> **FIRST CORRECTION, 2026-12-12, second audit. THE PHOSPHO ROWS BELOW ARE NOT
> USABLE.** Every phospho arm in this project predicted structures with a
> **broken peptide backbone**, while every non-phospho arm is clean. So the
> headline comparison -- "phosphate states move least, ordinary substitutions
> most" -- was comparing broken structures against intact ones. See "The phospho
> arms are geometrically defective" at the end. The mimic rows SURVIVE (they are
> 20/20 intact). The `sep6` row survives weakly at n=6. `sep4_sep6` and `tpo4`
> have **zero** intact samples and must not be quoted at all.

> **CORRECTED 2026-12-12, after an independent audit, and the correction cuts
> both ways.** (1) The reference pair below, **7CIQ vs 7DYN, is the wrong one**:
> it adds TWO phosphates at once. `7CIR vs 7DYN` differs by exactly one (SEP6)
> at constant allele, peptide and length, and is strictly better. (2) **A
> same-state crystal-form floor of ~2.2-2.5 Å at P6 Cα now has to be subtracted
> from every per-position number here** -- see "The crystal-form floor" at the
> end. (3) **P6 survives as the responding position**, and is stronger with the
> better reference: 7CIR→7DYN peaks at P6 = **6.77 Å**, higher than the 5.61
> quoted below. The model-side rows are unaffected by all of this, because they
> compare prediction to prediction with no crystal in the denominator.

The project's founding premise — "predicts the same conformation regardless of
state" — is **wrong as stated**, and the correction points somewhere more
useful. `scripts/score_state_sensitivity.py`.

## The measurement

7CIQ and 7DYN are the **same peptide sequence** (RRFSRSPIRR) in the same
allele: unphosphorylated, and di-phosphorylated at P4 and P6. So reality says
how far each position moves when the phosphates are added. The model's `none`
and `sep4_sep6` arms are the matching inputs (n=20 each, typing=off). Peptide
Cα, groove-180 frame.

| pos | REALITY (Å) | MODEL (Å) | ratio |
|---|---:|---:|---:|
| P1 | 0.265 | 0.121 | 0.46 |
| P2 | 0.191 | 0.067 | 0.35 |
| P3 | 0.286 | 0.113 | 0.40 |
| **P4** *(phospho)* | **0.298** | 0.145 | 0.49 |
| P5 | 1.433 | 1.128 | 0.79 |
| **P6** *(phospho)* | **5.608** | **1.556** | **0.28** |
| P7 | 3.798 | 1.214 | 0.32 |
| P8 | 1.992 | **2.465** | **1.24** |
| P9 | 1.142 | 0.919 | 0.80 |
| P10 | 0.216 | 0.156 | 0.72 |
| **mean** | **1.523** | **0.788** | **0.52** |

## Three things this says

**1. The model clearly does respond to the modification.** It moves **0.788 Å**
between states against a within-state sampling spread of **0.179 Å** — a factor
of **4.4**. Whatever else is true, "the same conformation regardless of state"
is not an accurate description. *This is the one claim here that does not depend
on the denominator, and it is the one to trust most.*

**2. The response is the wrong shape, not the wrong size.** Overall it is ~52%
of the real movement, which is not catastrophic. But position by position it is
badly distributed: it under-responds by 3–4× exactly where reality moves most
(**P6 0.28, P7 0.32**) and **over**-responds at P8 (1.24). The model spreads a
roughly-correct total displacement across the wrong residues.

**3. At P4, reality barely moves at all — 0.298 Å.** Adding a phosphate at P4
does **not** move the P4 backbone between these two deposits. The real backbone
response to phosphorylation is at **P6 (5.608 Å) and P7 (3.798 Å)**. So the
original framing, "diverges most at the positions of phosphorylation", holds for
P6 and is **false for P4**.

That last point reframes the whole project. Everything I have measured at P4 —
the 2.874 Å phosphorus error, chi1, the restraint arms, the Arg62 story — is a
**side-chain** problem at a position whose **backbone** is essentially
state-independent. That is a real problem, but it is not the insensitivity the
project was named after, and the two should not be conflated again.

## Honest limits, and they matter here

- **The denominator mixes two things.** 7CIQ and 7DYN are different crystals,
  so part of the 5.608 Å at P6 may be crystal-form or packing difference rather
  than a phosphorylation response. The ratios are therefore an *upper bound* on
  how much real movement the model is missing. The model-side numbers and the
  4.4× noise comparison are unaffected.
- **MSA-free.** These are chem-intervention runs, which all ran in
  single-sequence mode. The restraint work (`N_msa 12424`) is a different regime.
- **One state pair, one condition, one seed.** `none` vs `sep4_sep6` at
  typing=off. The other 11 arms and the `prune` condition are not scored here.
- The self-check has teeth: an identical input gives exactly 0.000000 Å and the
  crystal pair gives a non-trivial 1.523 Å mean, so the metric is not inert.

---

# The real defect: the phosphate token is UNDER-DIFFERENTIATED

`scripts/score_response_profile.py` runs the same measurement for all 12
modified states, both typing conditions. Per-position |mean(arm) − mean(none)|,
peptide Cα, groove-180 frame. **No crystal denominator is needed to see the
shape, so the crystal-form caveat does not apply to the model rows.**

The model's own split-half floor for "no response" is **0.093 Å**.

| arm | P4 | P5 | P6 | P7 | P8 | mean |
|---|---:|---:|---:|---:|---:|---:|
| *CRYSTAL (7DYN−7CIQ)* | 0.30 | 1.43 | **5.61** | **3.80** | 1.99 | *1.523* |
| *(noise floor)* | 0.06 | 0.11 | 0.11 | 0.19 | 0.17 | *0.093* |
| `sep4` | 0.30 | 0.48 | 0.43 | 0.41 | 0.35 | **0.329** |
| `sep6` | 0.10 | 1.08 | 1.56 | 1.67 | 1.72 | **0.701** |
| `sep4_sep6` | 0.14 | 1.13 | 1.56 | 1.21 | 2.47 | **0.788** |
| `tpo4` | 0.32 | 0.71 | 0.59 | 0.41 | 0.58 | **0.395** |
| `asp6` | 1.14 | 4.73 | 1.79 | 3.61 | 4.32 | **1.793** |
| `glu4` | 1.08 | 4.01 | 1.74 | 3.20 | 3.88 | **1.780** |
| `ala6` | 1.13 | 4.57 | 1.70 | 3.34 | 4.28 | **1.736** |
| `asn6` | 1.11 | 4.33 | 2.10 | 3.01 | 4.15 | **1.864** |
| `ala4_ala6` | 0.24 | 1.26 | 1.34 | 0.69 | 1.81 | **0.723** |

## What this says, and it is the clearest statement of the problem so far

**1. Every state produces a response far above the 0.093 Å floor.** There is no
insensitivity to explain. The model distinguishes all twelve inputs.

**2. The phosphate states produce the SMALLEST responses; ordinary
substitutions produce the LARGEST.** `sep6` moves 0.701 Å. **`ala6` — deleting
the side chain entirely — moves 1.736 Å, two and a half times more.** `asp6`
1.793, `asn6` 1.864, `glu4` 1.780. All of those *exceed* the crystal pair's own
1.523 Å.

So the model is not short of sensitivity at these positions. It has plenty, and
spends it freely on ordinary chemistry. It is **phosphorylation specifically**
that it treats as a near-no-op — as though SEP were barely different from SER.

**3. Combine that with the direction result and the diagnosis closes.** From
`RESULT_chem_direction_n20.md`: the mimics move the **wrong way** (asp6, asn6,
ala6 all strongly negative projections) while `sep6` moves the **right way**
(+0.94 to +1.20). Together:

> **The model gives a large, confident, WRONG response to an ordinary
> substitution, and a small, correct response to the real modification.**

That is a **representation** problem, not a geometry problem: the modified-residue
token is under-differentiated — close to its parent amino acid — while ordinary
residues are well separated. It is exactly what a rare token in a large model
looks like.

**4. It explains the restraint ceiling.** Single-pair restraints buy ~15–19% of
the phosphorus error and nothing at all on peptide Cα, and six pairs are worse
than one. Of course: geometric conditioning is being used to fight a weak
*representation*, and it works by content rather than satisfaction precisely
because it is injecting information, not enforcing shape.

**5. The shape is also displaced, not just damped.** Reality peaks at **P6
(5.61)**; `sep4_sep6` peaks at **P8 (2.47)**. The model puts its largest
movement two residues downstream of where it belongs.

## What this predicts, and therefore what to try next

If the token is under-differentiated, then **amplifying the modification's
representation should help, and more geometric restraints should not.** The
second half of that is already confirmed. Candidates for the first half,
in order of cost: re-weight or re-embed the SEP/TPO/PTR tokens; fine-tune on
phospho records only (our earlier whole-model fine-tune made chi1 worse, which
is consistent — it diluted rather than amplified); or feed the modification as
an explicit extra feature channel rather than a residue-type substitution.

## Limits

- **MSA-free.** All chem runs are single-sequence. The restraint work is not.
- The CRYSTAL row is one deposit pair and mixes phosphorylation with
  crystal-form difference. Every model row is free of that problem.
- These are means of n=20 against a 0.093 Å floor; the large values are far
  clear of it, but no per-position significance test has been run.
- Magnitude only. Direction comes from the separate projection analysis.
- The nine non-phospho arms are **bit-identical** across the two typing
  conditions and exactly the phospho arms move — the flag behaving as specified,
  for the second time.

---

# Why contact restraints CANNOT fix this: the position that moves touches nothing

`scripts/score_p6_environment.py`. MHC polar atoms within 5.0 Å of each
phosphate in 7DYN, waters excluded:

| phosphate | MHC polar contacts < 5 Å |
|---|---|
| **P4** | ARG 62 NH1 **2.698 Å**, GLU 63 OE2 4.471 Å, GLU 163 OE1 4.486 Å |
| **P6** | **none** |

**The P6 phosphate has no receptor contact at all.** It points into solvent.

Set that beside the response profile:

| | backbone movement, reality | receptor anchor | restraints help? |
|---|---|---|---|
| **P4** | 0.298 Å — state-independent | **3 contacts, one at 2.7 Å** | yes, +15–19% of a *side-chain* error, 0% on backbone |
| **P6** | **5.608 Å — the whole signal** | **nothing within 5 Å** | **impossible — there is no partner to name** |

So the restraint programme was structurally doomed, and not for the reason I
assumed. The position with a receptor anchor is the one that does not need to
move; the position that carries the entire state response has nothing to
restrain it to. **You cannot write an atom-contact restraint for an atom that
touches nothing.** Every arm I ran was the only kind of restraint this system
admits, and it was pointed at the only position where it was available.

It also explains the under-response at P6 mechanistically: there is **no
receptor interaction for the model to have learned.** P6's phosphate position is
set by solvent, peptide-internal geometry and packing. The model has no contact
signal to key on, so a weak token embedding is all it has — and a weak token
embedding is what it uses.

And the one restraint class that could reach P6 is **intra-peptide**, which this
channel **refuses** (`constraint_featurizer.py:80`). The only lever that could
work is the one that is closed.

Three independent lines now converge on representation:
1. Phosphate states move least, ordinary substitutions most (`sep6` 0.70 vs
   `ala6` 1.74) — the token behaves like its parent.
2. Inter-chain restraints cap at ~15–19% of one atom and 0% of the goal metric.
3. The position that needs to move has no inter-chain partner, and intra-chain
   restraints are refused.

## Limits
- One deposit (7DYN) for the contact census. 7CIQ/7RZD/7S79/7S7D/7S8F carry 0
  phospho residues and 7CIR/7RZJ/7S8A/7S8E carry 1, so **no other deposit in
  hand has a P6 phosphate to compare**. The P4 contact set is corroborated by
  the family work; the P6 "none" is a single structure.
- 5.0 Å polar-atom cutoff, waters excluded by construction.
- Self-check has teeth: it reproduces the known P4–Arg62 contact and fails if
  the two phospho lookups return the same residue.

---

# The crystal-form floor, and a correction to this report's reference

An independent audit challenged the use of 7CIQ/7DYN as the yardstick for "how
far should each position move". I recomputed everything myself; both of its
claims hold.

## 1. The reference was wrong, and the better one strengthens P6

| pair | what it adds | per-position peptide Cα (P1…P10) | peak |
|---|---|---|---|
| 7CIQ→7DYN *(used above)* | **SEP4 + SEP6 together** | 0.27 0.19 0.29 0.30 1.43 **5.61** 3.80 1.99 1.14 0.22 | P6 |
| **7CIR→7DYN** *(one phosphate)* | **SEP6 only** | 0.23 0.21 0.36 0.26 2.24 **6.77** 2.88 2.14 0.35 0.14 | **P6** |
| 7CIQ→7CIR | SEP4 only | 0.07 0.07 0.11 0.23 1.03 1.71 **4.67** 2.46 1.41 0.25 | P7 |

`7CIR→7DYN` is the only pair among the eleven deposits that differs by exactly
one phosphate at constant allele, peptide and length. **Both pairs that add SEP6
peak at P6**, and the cleaner one peaks higher (6.77 vs 5.61). The pair that
adds SEP4 peaks at P7. So "which position moves" is not arbitrary — it tracks
which residue was modified — and **P6 remains the right place to look.** The
audit's framing that the peak is pair-dependent is correct as stated but reads
as more damaging than the data supports.

**What does NOT survive: P4.** It moves 0.30, 0.26 and 0.23 Å across all three
pairs. Adding a phosphate at P4 does not move the P4 backbone, by any reference.

## 2. The crystal-form floor is large, and at P6 it is enormous

The EPR family has what Zhao lacks: several deposits per phosphorylation state,
so the floor is directly measurable. Groove-180 frame:

| pair | state | pepCα RMSD | **P6 Cα Δ** |
|---|---|---:|---:|
| 7RZJ vs 7S8A | **same (SEP4)** | 0.870 | **2.455** |
| 7RZJ vs 7S8E | **same (SEP4)** | 0.809 | **2.356** |
| 7RZD vs 7S8F | **same (none)** | 0.742 | **2.150** |
| 7S8A vs 7S8E | same (SEP4) | 0.287 | 0.279 |
| **7RZD vs 7RZJ** | **DIFFERENT (none→SEP4)** | **0.084** | **0.102** |
| 7S8F vs 7S8E | DIFFERENT | 0.074 | 0.137 |

**Two deposits differing in phosphorylation state agree to 0.084 Å, while two
deposits in the SAME state differ by 0.870 Å.** The split is by crystal cluster
({7RZD, 7RZJ} vs {7S8F, 7S8A, 7S8E}), not by state. So **~2.2–2.5 Å of the P6
displacement is a floor**, and the 6.77 Å signal is real but roughly 2.7× its
own floor rather than the clean 5.6 Å the report implied.

## 3. The goal bar sits inside crystal reproducibility

Same-state pepCα RMSD across EPR deposits: **0.287 to 0.870 Å, mean 0.677.**

**GOAL.md's target is median ≤ 0.66 Å. That is inside the envelope within which
the same peptide in the same state fails to reproduce itself across crystals.**
The model's current 0.728 Å is also inside it.

This needs saying out loud before anyone chases the metric further: the target
is at the level of crystal-to-crystal irreproducibility, so "recovering the
structure" as GOAL.md defines it may not be a well-posed request. It does not
make the work meaningless — the phosphate position error is 2.87 Å, far above
any floor, and the P6 response is 2.7× its floor — but **whole-peptide Cα RMSD
at 0.66 Å is the wrong bar**, and the per-position and per-atom quantities are
the defensible ones.

---

# The phospho arms are geometrically defective, and it invalidates the headline comparison

Found by the second independent audit, then measured by me. Peptide backbone
C(i)–N(i+1), which must be 1.20–1.45 Å:

| arm | samples with an INTACT backbone | min bond seen |
|---|---:|---:|
| `none` | **20/20** | 1.279 |
| `ala6` | **20/20** | 1.205 |
| `asp6`, `asn6`, `glu6`, `ala4` | **20/20** | — |
| `sep6` | **6/20** | — |
| `sep4` | **3/20** | 1.171 |
| `sep4_sep6` | **0/20** | **0.972** |
| `tpo4` | **0/20** | — |

A 0.972 Å peptide bond is not a conformation, it is a broken molecule. **The
defect is specific to the phospho arms**, in both `off` and `prune` conditions,
with potentials ON. Pruning the leaving atoms helps substantially (`sep4`
17/180 bad bonds → 2/180) but does not fix `sep4_sep6` (43/180 → 21/180).

## What this costs

Recomputed on backbone-intact samples only:

| arm | intact | mean displacement | was (all samples) |
|---|---:|---:|---:|
| `sep6` | 6/20 | **0.624** | 0.701 |
| `ala6` | 20/20 | **1.736** | 1.736 |
| `asp6` | 20/20 | 1.793 | 1.793 |
| `asn6` | 20/20 | 1.864 | 1.864 |
| `sep4_sep6` | **0/20** | **UNQUOTABLE** | 0.788 |
| `tpo4` | **0/20** | **UNQUOTABLE** | 0.395 |

**Retracted:** the `sep4_sep6` and `tpo4` rows, and any claim resting on them —
including the "response ratio 0.52" and the "4.4× its own noise" figure, both of
which used `sep4_sep6`.

**Survives:** the mimic rows, which are 20/20 intact, so **"ordinary
substitutions produce large responses and they point the wrong way" is
unaffected.**

**Survives weakly:** `sep6` at **n=6 intact**, 0.624 Å against `ala6`'s 1.736 Å.
The direction of the central claim — phosphorylation produces a much smaller
response than an ordinary substitution — still holds, on one arm with six
samples instead of four arms with twenty. That is a far thinner leg than the
report originally stood on, and it must be described that way.

**Untouched:** the source-level finding that a phosphoserine's residue type is
`UNK` (`RESULT_there_is_no_phospho_token.md`). That is a property of the code,
not of any output, and no amount of broken geometry bears on it.

## Why this matters beyond this report

**Every phospho prediction in the chem line carries this defect.** Any figure
computed from a phospho arm — including the projection result in
`RESULT_chem_direction_n20.md` — needs a backbone-integrity filter applied
before it can be believed. The mimic arms do not.

The lesson is mechanical, not conceptual: **no structural claim should have been
made from these runs without first checking that the molecules are chemically
valid.** A bond-length gate costs ten lines and would have caught this on the
first arm of the first run, on 2026-12-10, instead of after two reports and
several hundred samples.

## Graded by severity: the retraction was partly wrong, and the central claim survives

A peptide bond is 1.33 Å. My first gate used a single window (1.20–1.45) and
called everything outside it broken. A diffusion model stretching a bond to 1.47
is not the same event as one producing 0.88, and conflating them cost me a
claim I did not need to give up. Severe = **< 1.15 or > 1.60 Å**; `scripts/check_chem_validity.py`
now reports the deviation, not just a verdict.

| arm | condition | max deviation | worst bond | samples with a SEVERE bond |
|---|---|---:|---:|---:|
| `none` | prune | 0.052 | 1.382 | **0/20** |
| `ala6` | prune | 0.125 | 1.205 | **0/20** |
| **`sep6`** | **prune** | **0.079** | **1.409** | **0/20** |
| `tpo4` | prune | 0.178 | 1.152 | **0/20** |
| `sep4` | prune | 0.188 | 1.142 | 1/20 |
| `sep4_sep6` | prune | 0.450 | **0.880** | **18/20** |
| `sep6` | off | 0.287 | 1.617 | 2/20 |
| `sep4_sep6` | off | 0.382 | 1.712 | **15/20** |
| `sep4_sep6` | pot_prune *(potentials ON)* | 0.395 | 0.935 | **9/10** |
| `sep4_sep6` | pot_sham *(potentials ON)* | 0.307 | 1.637 | 6/10 |

### What this means

**USE THE `prune` CONDITION.** There, `none`, `ala6`, `sep6` and `tpo4` are all
chemically clean, and **`sep6`'s geometry is better than `ala6`'s.** So the
central comparison is valid at full n=20 on sound molecules:

> **`sep6` 0.604 Å versus `ala6` 1.736 Å**, both 0/20 severe, both n=20.

Phosphorylation still produces a much smaller response than deleting a side
chain, and that is no longer a claim about broken structures.

**`sep4_sep6` IS UNUSABLE EVERYWHERE** — 15/20, 18/20, 9/10 and 6/10 severe
across four conditions, including both potentials-ON runs. Two phosphates on one
10-mer appears to be beyond what this model can build. **Everything computed
from it stays retracted**, including the "response ratio 0.52" and the "4.4× its
own noise" figure.

**Potentials ON rescues the phosphoester bond but NOT the backbone.** `pot_prune`
holds OG–P at 1.537 Å with 0/10 detached, yet still has 9/10 samples with a
severe peptide bond. The two defects are independent and the audit's proposed
fix addresses only one of them.

**The detachment finding is untouched and remains severe.** 3.9–4.2 Å against a
1.54 Å bond is a factor of 2.6, in 120/120 typed samples. That is not a graded
stretch and no threshold choice softens it.
