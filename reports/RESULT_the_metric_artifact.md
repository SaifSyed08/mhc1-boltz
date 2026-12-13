# The phosphopeptide "failure" is a metric artifact: we compared a distal side-chain atom against a backbone RMSD

2026-12-12. Answers a direct challenge from Saif: *if 7DYN's error is usual, why
do ordinary peptides show so much less error, and why the insensitivity to
states?* The premise turns out to be the problem, and so did both of my previous
framings.

## The answer in one line

**7DYN is predicted BETTER than an ordinary peptide at position 4 — in backbone
and in χ1 — and comparably at the distal atom.** The apparent contrast exists
because for 7DYN we quote the **phosphorus** error (a distal side-chain atom) and
for ordinary peptides we quote **peptide Cα RMSD**, which never sees a side chain
at all.

| quantity at peptide position 4 | 7DYN (SEP, n=210) | ordinary 9-mers (n=58) | 7DYN is |
|---|---:|---:|---|
| Cα error | **0.481 Å** | 0.813 Å | **better** |
| χ1 \|offset from crystal\| | **32.8°** | 61.0° (median) | **better** |
| χ1 prediction clustering R | **0.969** | 0.513 (13/50 above 0.8) | **far tighter** |
| distal side-chain atom error | 2.359 Å (P) | 2.154 Å (median) | **60th percentile** |

Ordinary P4 distal errors: min 0.33, p25 1.48, **median 2.15**, p75 2.97, max
10.92 Å. 7DYN's phosphorus at 2.359 Å sits at the **60th percentile — inside the
ordinary range.** There is no categorical phosphate failure here.

All measurements in the peptide-optimal frame, identical convention both sides.

## Why ordinary peptides "look fine"

Two compounding reasons, both artifacts of the summary statistic:

1. **The headline averages over positions.** Per-position Cα error across 58
   ordinary 9-mers: P1 0.51, P2 0.46, P3 0.54, **P4 0.81, P5 1.01, P6 1.28**,
   P7 0.74, P8 0.53, P9 0.60 Å. Centre P4-P6 median **1.033 Å** against anchor median **0.527 Å** (quoted as raw medians on purpose: the ratio is 1.961, which collides confusingly with the 95% z-score 1.960 and is **not** derived from it — the script computing it contains no CI code). A
   whole-peptide number is dominated by the well-predicted anchor positions.
2. **Cα RMSD cannot see side chains.** Ordinary P4 side chains are badly placed —
   distal atoms **2.154 Å** off, χ1 off by a median **61.0°**, with χ1 >25° wrong
   in **39/50** structures. None of that appears in a Cα RMSD. We have been
   holding the phosphate to a standard we never applied to anything else.

So the correct statement is the reverse of the premise: **ordinary peptides have
MORE error at P4 than 7DYN does**, on every like-for-like comparison available.

## The insensitivity to states

The EPR ladder is the only place state-sensitivity was tested, and **it had no
power**: across its 7 deposits the crystal P4 φ spans **12.3°** (Mardia sd 4.7°)
and SER vs SEP permutes at **p = 0.50**. Reality is state-insensitive at that
site, so model insensitivity there is not evidence of anything. *(A search for
other matched phospho/non-phospho pairs returned 0/13, but it also failed to
match sequences against themselves — the RCSB sequence service rejects 9-mers as
too short. That was a failed search, not a negative result, and is not used
here. The genuine matched pair is 7RZD/7S8F (SER) against 7RZJ/7S8A/7S8E (SEP),
and it is the ladder above.)*

What the χ1 numbers do show is **confidence without accuracy**: at the
phosphosite the model's χ1 is tightly clustered (R = 0.969) and 32.8° wrong. That
is a rotamer-preference signature, and rotamer preference is state-independent by
construction — which is a coherent account of insensitivity. But since the model
is *better* at this χ1 than at ordinary P4 side chains, **no phospho-specific
blindness is demonstrated.**

## A new caveat that weakens earlier P6 claims

7DYN's two phosphosites are not equally well determined (structure mean
B = 27.89):

| | χ1 atoms mean B | P | O3P |
|---|---|---|---|
| SEP4 | 31.80 (**1.14×** mean) | 38.56 (1.38×) | 41.24 (1.48×) |
| SEP6 | 55.58 (**1.99×** mean) | **86.42 (3.10×)** | 78.68 (2.82×) |

Occupancy is 1.00 throughout, so **SEP4's χ1 = 39.9° is reliable** and the
analysis above stands. But **SEP6's phosphate is poorly ordered** — P at 3.10×
the structure mean. Every claim that rests on agreement at P6, including
"P6 is predicted well" and "P6 can be sampled", is weaker than stated: agreement
with a poorly-ordered site is cheap.

## What this retracts and what it leaves

- **Retracts my own framing from earlier today** in
  `RESULT_p4_is_a_position_problem.md`: I said 7DYN's P4 error was "typical",
  justified on ψ alone, while the quantity everyone quotes is the phosphorus
  atom. The right comparison is distal-atom-to-distal-atom, and on that
  comparison 7DYN is at the 60th percentile — the conclusion survives but the
  reasoning given for it was wrong.
- **Also retracts the intermediate claim** I formed one step later, that the
  phosphate shows a specific side-chain failure. The matched control kills it:
  ordinary P4 distal atoms are 2.154 Å off and 7DYN's is 2.359 Å.
- **Stands:** position 4–6 is where the model's peptide error lives (1.96× the
  anchors), and side-chain placement there is poor across the board
  (χ1 median 61° wrong). `RESULT_phosphosites_not_special.md` and
  `RESULT_p4_is_a_position_problem.md` §spread/slope/bias are unaffected —
  they are backbone-only and frame-free.

## Not claimed

- 7DYN predictions come from `prune_bigN`/`pot_prune` (PROVENANCE
  `checkpoint_name: pre`, 200 + 10 samples); the ordinary set from
  `bon_coords_s1` (`boltz1_conf.ckpt`). Both appear to be the pretrained
  checkpoint but **I have not verified they are byte-identical**, and the
  sampling presets differ.
- One structure against 58. 7DYN's percentile is a single draw.
- Ordinary distal atoms span 13 residue types of differing side-chain length;
  phosphoserine's P is 4 bonds from Cα, comparable to ASP/ASN CG but shorter than
  ARG CZ. **Lever-arm length is not matched**, which if anything favours the
  ordinary arm.
- No statement here about whether a *restrained* or fine-tuned model behaves
  differently.

## The trap

**Never compare a distal side-chain atom error to a backbone RMSD.** This project
has been quoting a 2.4 Å phosphorus error against a 0.73 Å peptide Cα RMSD and
treating the gap as a phosphate pathology for weeks. They are different atoms at
different lever arms, and the model's own ordinary behaviour at the same position
produces the same number.
