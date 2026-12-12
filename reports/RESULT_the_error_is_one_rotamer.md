# chi1 carries a quarter to a third of the phosphate error — not all of it

> **THE TITLE OF THIS REPORT WAS AN OVERCLAIM AND IS CORRECTED, 2026-12-12.**
> It read "the phosphate error is one rotamer angle". An exact
> single-degree-of-freedom counterfactual (§6) says chi1 alone accounts for
> **21.5% / 32.1%** of the free model's phosphate error across two seeds, not
> all of it — and on the **restrained** arms, imposing the crystal's chi1 makes
> the answer *worse*. The per-atom error walk and the N···OG statistics below
> are unchanged and still hold; what was wrong was reading "the error grows
> along the side chain" as "the error IS chi1".

> **SECTION 2'S CONCLUSION IS RETRACTED, 2026-12-12, by my own pre-registered
> test.** I argued that family-transferable pairs could not help because the
> model already satisfies them, and I pre-registered that `g63_invariant`
> (`pep4 OG — Arg62 CZ`, already satisfied to 0.296 Å) would "buy little or
> nothing". I committed that prediction in 978434c *before* the job read out.
> **It bought −0.536 Å at p=0.0056 — the largest single-pair effect in this
> project** — and −0.424 Å against its own sham at p=0.010.
>
> It did so while moving the restrained distance **away** from both the demand
> and the crystal: `free` 4.705 → `invariant` 3.836, against a demand of
> 4.3–5.6 and a crystal value of 5.001. So the vacuity argument does not apply
> to this channel. The measurements in section 2 stand; the inference from them
> does not. **All thirteen held-out conserved pairs are candidates, not dead
> ends** — `g63_stack6` (jobs 3673747/3673748) tests whether they add.

2026-12-12. **Zero GPU.** The most useful thing I have found on this family, and
it reframes the restraint work: it says what the ceiling on *any*
knowledge-based restraint is, and where the one remaining opening is.

## 1. The error originates at chi1 and compounds outward

Per-atom position error of residue 4, superposed on groove-180 (which fits to
0.171 Å, so this is rotamer error and not fold error), n=10 per arm, seed 202:

| arm | N | CA | CB | OG | P |
|---|---:|---:|---:|---:|---:|
| `g63_free_s202` | 0.366 | 0.495 | **1.332** | **2.423** | **2.874** |
| `g63_tri_v2` (oracle) | 0.302 | 0.473 | 1.227 | 1.728 | 1.659 |
| `g63_prior` | 0.329 | 0.474 | 1.155 | 2.312 | 2.446 |

The error grows monotonically along the side chain. The backbone is nearly
right; the phosphate is 2.87 Å out. **So the phosphate is not misplaced — it is
carried out of place by the atoms it hangs off.**

Which torsion? There are two:

| torsion | 7DYN | model error, `free` | conserved across the family? |
|---|---:|---:|---|
| chi2 = CA–CB–OG–P | +163.5° | **+19.9° ± 7.5** | **yes** — anti in all six deposits (163.5, −158.0, 178.4, 173.2, 169.7, 176.8) |
| chi1 = N–CA–CB–OG | +39.9° | **+69.8°** | **no** — Zhao +40…+81, EPR −57…−73 |

**chi2 is already right and nothing is available to gain there. chi1 is wrong by
about 70°, and OG and P simply inherit it.** (chi1 scatter is quoted as a mean
only; the per-sample circular spread is large and a circular sd on it would be
misleading, so it is not quoted — `R` was not checked.)

## 2. Transferable pairs are already satisfied — which turned out NOT to mean they are useless

I searched **all 12,990** (peptide-residue-4 atom × receptor atom ≤ 180) pairs
present in all six phosphorylated deposits, selected the tightest on the **EPR
family alone** (7RZJ/7S8A/7S8E — a different peptide, `EPRSPSHSM`, a different
scaffold, a different length, so 7DYN plays no part in the selection), and
validated on the **Zhao family**. 13 of the top 15 held at < 1.2 Å spread.

Then I ran the vacuity check that should gate every restraint arm — *is the
model actually wrong about this pair?*

| pair | 7DYN | family range | model | error | verdict |
|---|---:|---:|---:|---:|---|
| pep4 N — Tyr159 CD1 | 5.112 | 5.1–5.4 | 5.123 | **+0.011** | VACUOUS |
| pep4 N — Tyr159 CE1 | 5.291 | 5.3–5.6 | 5.316 | +0.025 | VACUOUS |
| pep4 C — Tyr159 CG | 7.718 | 7.6–8.1 | 7.747 | +0.030 | VACUOUS |
| pep4 N — Tyr159 CZ | 6.046 | 6.0–6.4 | 6.106 | +0.060 | VACUOUS |
| pep4 N — Tyr159 OH | 6.637 | 6.6–7.1 | 6.713 | +0.076 | VACUOUS |
| **pep4 OG — Arg62 CZ** | 5.001 | 4.5–5.4 | 4.705 | **−0.296** | **VACUOUS** |
| pep4 CB — Arg62 CZ | 4.319 | 4.2–5.7 | 3.833 | −0.486 | marginal |
| pep4 OG — Ile66 CD1 | 5.000 | 3.7–5.7 | 5.440 | +0.439 | marginal |
| **pep4 P — Arg62 NH1** | 3.334 | **3.3–6.8** | 5.986 | **+2.652** | **WRONG — but not conserved** |

**Every pair that transfers across families is one the model already predicts to
within 0.01–0.30 Å. The only pair it gets badly wrong is the one pair whose
value is not conserved** (spread 3.42 Å across the family; see
`RESULT_the_prior_is_state_dependent.md`).

**I read that as a ceiling, and I was wrong.** The reasoning was: a demand the
model already meets cannot inform it, so prior knowledge about contacts is
exhausted. I pre-registered the consequence — `g63_invariant` should buy little
or nothing — and committed it before the job ran.

**The result (job 3673657, seed 202, `use_msa=true`, `N_msa 12424`, n=10):**

| arm | demand | P error (Å) | vs `free` | p |
|---|---|---:|---:|---:|
| `g63_free_s202` | none | 2.874 | — | — |
| `g63_invariant_sham` | OG–Arg62 CZ +4 Å | 2.762 | −0.112 | — |
| **`g63_invariant`** | **OG–Arg62 CZ 4.3–5.6** | **2.338** | **−0.536** | **0.0056** |
| `g63_prior` | P–Arg62 NH1 3.8–4.3 | 2.446 | −0.428 | 0.021 |

`invariant` − `sham` = **−0.424 Å, p=0.010**, so it is content. And it is the
**largest single-pair effect measured in this project**, beating the
deposit-specific `g63_prior`.

**It replicates at an independent seed** (job 3673658, `N_msa 12424` verified):

| contrast | seed 202 | seed 303 |
|---|---|---|
| `invariant` − `free` | −0.536, p=0.0056 | **−0.545, p=3.2e-05** |
| `invariant` − `sham` (content) | −0.424, p=0.010 | **−0.503, p=1.1e-05** |

Arm means 2.338 (s202) and 2.304 (s303) — within 0.034 Å. So **a demand built
entirely from cross-family crystallography removes about 19% of the phosphate
error, reproducibly, by its content.** No measurement of 7DYN beyond its being
1 of 6 deposits enters the window.

Now the part that matters for mechanism. The realized `OG — Arg62 CZ` distance:

| arm | realized | demand | crystal |
|---|---:|---|---:|
| `g63_free_s202` | 4.705 | — | 5.001 |
| `g63_invariant` | **3.836** | 4.3–5.6 | 5.001 |
| `g63_invariant_sham` | 4.598 | 8.3–9.6 | 5.001 |

**The free arm was already inside the window. The restrained arm left it, and
moved further from the crystal — and the phosphate got better by 0.54 Å.**

So this channel does not behave like a geometric constraint in any respect:
it improves the answer without satisfying its demand (§ the 1-of-20 result in
`RESULT_phosphate_is_controllable.md`), and here while moving *against* it.
What it responds to is the *content* of the numbers, not their satisfaction.

**Consequence, and it reopens the whole route:** the vacuity precheck is not a
valid filter for this channel. The thirteen held-out conserved pairs are all
candidates. `g63_stack6` restrains six non-redundant ones together — every
window the range over six deposits spanning two peptides and two scaffolds —
against a sham with matched pair count and matched token count, plus a variant
that adds the intra-peptide chi1 pair. Jobs **3673747 / 3673748**, seeds 202
and 303.

**What I will NOT claim:** that effects stack linearly. Single-pair effects are
−0.43 to −0.54 Å and the three-pair oracle is −1.22 Å, which is sub-additive.
The stack is a test, not a prediction.

## 3. The one opening left, and it is intra-peptide

chi1 is a **1-4 torsion**, so its magnitude is fixed by the **N···OG distance** —
which a distance-only schema can express. And unlike every contact pair, this
one is both conserved *and* violated:

| | N···OG (Å) |
|---|---|
| 7DYN / 7CIR / 7CIS (Zhao) | 2.622 / 3.048 / 2.865 |
| 7RZJ / 7S8A / 7S8E (EPR) | 2.884 / 2.980 / 2.815 |
| **all six deposits** | **2.622 – 3.048** |
| `g63_free_s202` prediction | **3.274 ± 0.089** |
| its ten samples | 3.17 3.18 3.20 3.21 3.24 3.26 3.30 3.35 3.41 3.43 |

**All ten samples lie above the maximum of all six deposits.** The sd is 0.089,
so this is a systematic bias, not scatter. The model over-opens chi1 by about
0.23–0.65 Å of N···OG in every draw.

So `g63_chi1` demands **N···OG ∈ [2.6, 3.05]**, and it is the first demand in
this project that is simultaneously:

- **prospective** — the window is the range over six deposits spanning two
  peptides and two scaffolds, not this record's measurement;
- **non-vacuous** — the model never enters it;
- **aimed at the cause** rather than the symptom;
- **free of receptor geometry entirely** — both atoms are on the peptide, so it
  assumes nothing about the groove, the allele or the contact.

**Jobs 3673712 / 3673713**, seeds 202 and 303: `g63_chi1`, `g63_chi1_sham`
(3.3–3.6 Å — wrong, and *satisfiable*, since a 1-4 N···OG distance is physically
bounded near 2.4–3.6 Å, so a +4 Å sham would be impossible and its silence would
mean nothing), and `g63_chi1_prior` (chi1 **+** the P–Arg62 NH1 prior, to test
whether they add).

**Pre-registered:** `g63_chi1` reduces the P position error relative to
`g63_free_s202` (2.874 Å), and beats its own sham. If chi1 is the cause, fixing
it should move OG and P without any receptor information at all.

## 4. It is not a Protenix quirk — Boltz-1 does it too, and fine-tuning makes it worse

The effect above was found in Protenix restraint runs. **Boltz-1's own
validation eval shows the same thing**, on a different code path, a different
model and a different checkpoint — `scripts/score_chi1_multirecord.py`:

| record | crystal N···OG | Boltz-1 `pre` | Δ | Boltz-1 fine-tuned | Δ |
|---|---:|---:|---:|---:|---:|
| 7CIR | 3.048 | 3.128 | +0.080 | 3.440 | +0.392 |
| 7CIS | 2.865 | 3.150 | +0.285 | 3.178 | +0.313 |
| 7DYN | 2.622 | 3.324 | **+0.703** | 3.557 | **+0.936** |
| mean | | | **+0.356** | | **+0.547** |

**3 of 3 records over-open, in both configurations, and fine-tuning makes it
~50% worse.** Together with Protenix (+0.652 on 7DYN), the same systematic
error appears in three model configurations across two codebases. It is a
property of the model family, not of one run.

Two things keep this honest:

- **Only 3 of the 7 phospho validation records are usable.** The eval dumps no
  atom names, so they must be recovered by index from the processed structure —
  and for 7RZJ, 7S7F, 7S8A and 7S8E the dump has **fewer atoms** than the
  structure, so the mapping is invalid. The script refuses those rather than
  reporting a number. This is the blocker `STATUS.md` recorded; it is open only
  where the counts match.
- `epr_pre_a` and `epr_pre_b` give **identical** numbers, so they are one
  configuration, not two. The independent count is 2 configurations, 3 records,
  3 samples each.

The mapping is verified two ways: internal pairwise distances agree with the
processed structure to **0.0000 Å** over 300 random pairs (a raw coordinate
diff is ~19 Å because the dump is in another frame — reading that as a mismatch
would have discarded all three valid records), and the crystal N···OG values
read out of the dump match those measured independently from the deposited CIFs
by a different parser, to three decimals.

## 5. The defect is phospho-SPECIFIC: ordinary serine chi1 is fine

The strongest available control is **ordinary SER and THR in the same records** —
same model, same samples, same frame, same parser. `score_ser_control.py`:

| residue class | n | crystal N···OG | predicted | Δ | over-open |
|---|---:|---:|---:|---:|---:|
| ordinary SER | 64 | 3.030 | 3.056 | **+0.026 ± 0.163** | 35/64 (55%) |
| ordinary THR | 81 | 2.960 | 2.971 | **+0.011 ± 0.061** | 43/81 (53%) |
| **phospho-SER (SEP)** | **5** | 2.883 | 3.073 | **+0.190 ± 0.337** | **4/5** |

**The model places ordinary serine and threonine chi1 essentially perfectly** —
Δ within noise of zero, and the *direction* is a coin flip (53–55%). It is only
the phosphorylated ones that open up. So this is **not a miscalibrated generic
rotamer prior that phospho residues inherit; it is specific to the phospho
chemistry**, which is what makes it addressable.

A label-shuffle permutation test of SEP against ordinary SER in the same
records gives **p = 0.0477 at n=5 vs n=64**. That is right at the boundary with
five observations, so **this is suggestive, not established.** It is the kind of
claim one more eval run with more phospho records would settle, and the four
refused records are exactly those records.

### They are not equally wrong, and the worst one is position 4

| record | residue index | crystal | predicted | Δ |
|---|---:|---:|---:|---:|
| 7CIR | 3 | 3.048 | 3.128 | +0.080 |
| 7CIS | 3 | 2.865 | 3.150 | +0.285 |
| 7CIS | 5 | 2.734 | 2.959 | +0.224 |
| **7DYN** | **3** | **2.622** | **3.324** | **+0.703** |
| 7DYN | 5 | 3.146 | 2.805 | **−0.341** |

Indices 3 and 5 are the two phospho sites, 0-indexed — peptide positions **4
and 6**. Every position-4 SEP over-opens (+0.080, +0.285, +0.703); the two
position-6 SEPs disagree in sign. And the single worst residue in the set is
**7DYN position 4**, the exact residue this whole project is about.

That is a fourth independent line arriving at the same place: **P4 is the
position that breaks**, and at P4 the breakage is a chi1 over-opening.

## 6. What chi1 alone can buy: an exact counterfactual

Rather than wait for the GPU, rotate the side chain beyond CB about the CA–CB
axis by exactly the amount that sets chi1 to the crystal's value, keeping the
model's backbone, its chi2, and every bond length and angle. That changes chi1
and nothing else. `scripts/score_chi1_counterfactual.py`:

| arm | n | chi1 (circ. mean) | P error | P error, chi1 fixed | removed | |
|---|---:|---:|---:|---:|---:|---:|
| `g63_free_s202` | 10 | +104.7° | 2.874 | **2.255** | **+0.619** | **21.5%** |
| `g63_free_s303` | 10 | +93.0° | 2.849 | **1.935** | **+0.915** | **32.1%** |
| `g63_tri_v2` | 10 | +124.3° | 1.659 | 2.013 | **−0.354** | −21.3% |
| `g63_invariant` | 10 | −155.1° | 2.338 | 2.701 | **−0.363** | −15.5% |

Crystal chi1 is **+39.94°**, chi2 **+163.46°**.

**Two findings, and the second is the more important.**

**(a) chi1 is necessary but NOT sufficient.** Perfect chi1 on the free model
still leaves **1.94–2.26 Å** of phosphate error. So the remaining two thirds sit
in the backbone placement, the CB position, or chi2 — not in this torsion. Any
claim that fixing one rotamer solves the family is wrong, mine included.

**(b) The restraint does NOT work through chi1.** On both restrained arms,
imposing the crystal's chi1 makes the phosphate *worse* — and their chi1 is
*further* from the crystal (+124°, −155° vs +40°) while their P error is
*lower*. The restraint reaches a better phosphate position by a route that is
partly opposed to the chi1 correction.

This predicts, before `g63_chi1` reads out (3673712/3), that **a chi1 demand
and the contact demands will not simply add.** If `g63_chi1` helps, it should
help the *free* model and conflict with `v2`, not stack with it.

## Honest limits

- **N···OG is invariant to the sign of chi1**, so this constrains the rotamer's
  *opening*, not its *well*. The deposits disagree about the sign anyway (Zhao
  positive, EPR negative), so a prospective demand should be silent on it — but
  this must not be described as fixing the rotamer.
- **The pair search selected on EPR and validated on Zhao, and 7DYN is one of
  the three Zhao deposits.** So the *selection* is genuinely held out, but the
  *window* draws on 7DYN as 1 of 6 deposits. Not fully blind; far better than
  the oracle. The clean version needs a seventh deposit.
- The EPR trio has byte-identical inputs, so it counts as **one** independent
  observation, not three. Effective n is 4 deposits.
- chi2 being "already right" is measured on one record. The claim that there is
  nothing to gain there is about 7DYN.
- One checkpoint, one family for the predictions, n=10 per arm.

## Reproduce

```
.venv/bin/python -I scripts/build_restraint_input.py --self-test
.venv/bin/python -I scripts/build_restraint_input.py --list
```
