# The phosphate error is one rotamer angle, and the pairs that transfer are the ones already satisfied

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

## 2. The brutal trade-off: transferable pairs are already satisfied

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

That is a real ceiling, and it is the honest answer to "where does the rest of
the 58% come from": **not from crystallographic prior knowledge about contacts.**
The information the model is missing is exactly the information that does not
transfer between deposits. The 42% is an upper bound not only for this record
but for any contact-based demand derived from family geometry.

This also makes a **pre-registered prediction about `g63_invariant`** (jobs
3673657/3673658), which is still in the queue: its demand is `pep4 OG — Arg62
CZ`, and the model already satisfies it to 0.296 Å. **It should buy little or
nothing.** It was built before this measurement existed. If it produces a large
improvement, this section is wrong.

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
