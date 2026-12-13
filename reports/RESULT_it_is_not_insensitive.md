# The model is NOT insensitive to phosphorylation state. Its sensitivity is the wrong SHAPE.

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
