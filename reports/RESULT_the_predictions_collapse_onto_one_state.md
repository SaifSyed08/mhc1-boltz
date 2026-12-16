# The predictions collapse onto one state, and the response that survives is confined to pre-cutoff pairs

Date: 2026-12-15. All numbers from EXISTING keyed dumps — no GPU. New scripts:
`scripts/analysis/cross_error_matrix.py`, `scripts/analysis/salt_bridge_occupancy.py`.
Frame convention identical to `score_state_contrast.py` (shared groove CA, `ref = A`'s truth
groove, every sample mapped through its own groove fit). All arms 50 samples, both members.

## 1. The cross-error matrix

Every prediction scored against BOTH deposited truths in one common frame. Mean peptide Cα
RMSD in Å. `A->B` means "state A's prediction against state B's crystal".

**Pretrained (`zeroshot`)**

| pair | \|D\|xtal | A->A | A->B | B->A | B->B | min A->A | min B->B | verdict |
|---|---|---|---|---|---|---|---|---|
| 7cir:7dyn | 2.534 | 2.309 | **1.551** | 2.608 | **0.982** | 1.449 | 0.389 | COLLAPSE onto B |
| 7ciq:7cir | 1.843 | 1.830 | 2.543 | **1.632** | 2.309 | 1.267 | 1.449 | COLLAPSE onto A |
| 7ciq:7dyn | 2.314 | 1.830 | **1.165** | 1.969 | **0.981** | 1.267 | 0.389 | COLLAPSE onto B |
| 4nny:4nnx | 1.698 | **0.732** | 1.432 | 1.413 | **0.711** | 0.376 | 0.461 | **DIAGONAL (responds)** |
| 7s8f:7s8a | 0.290 | 0.641 | 0.674 | 0.748 | 0.787 | 0.448 | 0.394 | uninterpretable |
| 7s7e:7s7f | 0.143 | 0.559 | 0.560 | 0.482 | 0.490 | 0.254 | 0.292 | uninterpretable |

**The clean contrast is unambiguous.** Given the mono-phosphorylated input, the model produces
a structure **0.76 Å closer to the di-phosphorylated crystal than to its own** (1.551 vs 2.309).
Its 0.98 Å accuracy on 7DYN is therefore not evidence that it responds to the second phosphate.

The two control pairs are listed for completeness only: their crystal separation (0.29, 0.14 Å)
is far below the ~0.5–0.8 Å prediction error, so the matrix cannot resolve anything there and the
verdict column is noise. **Do not cite their labels.**

**7CIR is its own basin, and the model never enters it.** Its prediction is nearer *both* other
crystals (1.632 from 7CIQ, 1.551 from 7DYN) than its own (2.309).

### Fine-tuning deepens the collapse

| arm | 7cir A->A | 7cir A->B | 7dyn B->B | min 7cir A->A |
|---|---|---|---|---|
| zeroshot | 2.309 | 1.551 | 0.982 | **1.449** |
| ft | 2.344 | 1.447 | 0.932 | 1.915 |
| diff | 2.355 | 1.445 | 0.915 | 1.677 |

Both fine-tuned arms move the 7CIR prediction *further* toward the 7DYN crystal and *raise* the
best-of-50 error on 7CIR. On 4nny/4nnx the diagonal sharpens (0.732/0.711 → 0.369/0.419 for `ft`).

## 2. The confound that dominates the interpretation

`4nny/4nnx` is **pre-cutoff** — inside Boltz-1's training data. `7ciq/7cir/7dyn` are
**post-cutoff**. The pattern is exactly:

```
pre-cutoff pair, large |D|   -> DIAGONAL (responds)
post-cutoff pairs, large |D| -> COLLAPSE
post-cutoff pairs, tiny |D|  -> cannot discriminate
```

which is what memorisation predicts. **This is the most important statement in this report and
it rests on ONE informative post-cutoff pair.** 3fqt/3fqu is also pre-cutoff; 7s8f/7s8a and
7s7e/7s7f have crystal separations below the error floor. So the clean test — "does any
post-cutoff pair with a resolvable \|D\| respond?" — currently has n = 1.

It also reframes every fine-tuning result in the repo: `ft` and `diff` were trained on a pair
the pretrained model already got right by memory.

## 3. Is the missing conformation ever sampled?

Best-of-50 against the 7CIR crystal: **1.449 Å**, against a mean of 2.309 Å. So a perfect
oracle over 50 existing draws buys **0.86 Å** — far more than the 0.16 Å an oracle over 3 draws
bought in `RESULT_reranker_ceiling.md`. The basin is approached but not reached; in-basin for
this record is ≈1.1 Å.

Both fine-tuned arms destroy this: min 1.449 → 1.915 (`ft`), 1.677 (`diff`). Consistent with the
earlier burial observation that fine-tuning removed the model's uncertainty rather than
correcting it.

## 4. Salt-bridge occupancy at P4

The deposits disagree about which peptide arginine holds the P4 phosphate:

```
7CIR (10-mer, P4)     SEP4:O3P -- ARG5:NE  3.32 A     partner = Arg5
7CIS ( 9-mer, P4+P6)  SEP4:O3P -- ARG5:NE  2.70 A     partner = Arg5
7DYN (10-mer, P4+P6)  SEP4:O1P -- ARG1:NE  2.92 A     partner = Arg1
SEP6 in 7DYN and 7CIS: no peptide arginine within 6 A
```

7CIS refutes the clean reading: it is di-phosphorylated and keeps the Arg5 partner, so partner
identity does **not** track phosphorylation state.

Predictions, 4.0 Å window between any phosphate O and any guanidinium N, cutoff fixed before
looking:

| arm | record | ARG1 (crystal) | ARG5 (crystal) | ARG1 hits | ARG5 hits |
|---|---|---|---|---|---|
| zeroshot | 7cir | 5.23 | **3.32** | 4/50 | **11/50** |
| zeroshot | 7dyn | **2.92** | 7.74 | **30/50** | 21/50 |
| ft | 7cir | 5.23 | **3.32** | 8/50 | 11/50 |
| ft | 7dyn | **2.92** | 7.74 | 35/50 | 28/50 |
| diff | 7cir | 5.23 | **3.32** | 6/50 | 10/50 |
| diff | 7dyn | **2.92** | 7.74 | 31/50 | 23/50 |

**The model is not bimodal — it is smeared.** On 7DYN, 30 samples engage the correct Arg1 *and*
21 engage Arg5, which the crystal places at 7.74 Å; the counts sum past 50, so many samples
contact both. On 7CIR it forms the correct Arg5 bond in only 11 of 50 and most often forms
neither. The phosphate is being parked in a generic arginine-rich neighbourhood rather than
assigned a partner.

**Caveat on the `min` column of the raw tool output:** minimum distances of 0.49–1.33 Å are
clashes, not bonds. Modified-residue samples are known to break covalent geometry in ~68% of
cases, so any analysis keying on the minimum must apply the chemical-validity gate first.

## 5. Differential rescoring: real signal, too small to be a method

Does forming the **sequence-implied** bond (7CIR → Arg5, known without the crystal) predict lower
error? Window 2.5–4.0 Å, excluding clashes.

| arm | n bonded | err(bonded) | err(not) | delta | rho(dist, err) |
|---|---|---|---|---|---|
| zeroshot | 9/50 | 2.224 | 2.328 | **−0.105** | **+0.344** |
| ft | 9/50 | 2.329 | 2.347 | −0.017 | +0.302 |
| diff | 8/50 | 2.351 | 2.356 | −0.006 | +0.300 |

The correlation is consistent and in the right direction in all three arms, and **+0.30 to +0.34
against Boltz's own confidence at ρ = −0.08** on the same quantity. A crystal-free chemical
criterion carries roughly 4× more information about peptide placement error than the model's
learned confidence does. But the selection gain is ~0.1 Å on 9 of 50 samples: a signal, not a
rescorer.

## 6. Two hypotheses withdrawn

- **"Confidence is computed in a phosphate-derived frame."** WRONG. `compute_frames_nonpolymer`
  is called on nonpolymer tokens only (`featurizer.py:820`) and SEP retains protein `mol_type`;
  `plddt_loss` keys off `r_set_to_rep_atom` and `mol_type`, not `frames_idx`. Frames feed PAE,
  not pLDDT. Withdrawn before it was built on.
- **"The model is a single-answer predictor."** REFUTED as a general law by 4nny/4nnx, where the
  pretrained diagonal is clean (0.73/0.71 against 1.43/1.41 off-diagonal). Replaced by the
  narrower and more troubling claim in §2, which carries its own n = 1 limit.

## Limits

1. One informative post-cutoff pair. The memorisation reading is consistent with everything here
   and established by nothing.
2. Both controls are below the error floor and contribute no information.
3. §4 is correlational: a salt bridge may be a consequence of backbone placement, not its cause.
4. The arginine side chains carry B-factors of 33–44 Å² in both deposits, among the least
   reliably placed atoms in the structures.
5. §5's bonded subsets are n = 8–9; the delta is not resolved against zero and no interval is
   quoted because none would be meaningful at that count.
6. Nothing here addresses the crystal-packing confound; it is orthogonal to it.
