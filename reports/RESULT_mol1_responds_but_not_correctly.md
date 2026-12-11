# Mol-1 responds to the modification, but the response is not systematically correct

> **Superseded and partly vindicated, 2026-12-11.** `RESULT_mol1_signed_direction.md`
> extends this measurement and, after an independent audit, retracts its own
> first headline. Two things from THIS file turned out to be right and were
> wrongly overturned there: 7CIR should be excluded as noise on a 2.9 A
> prediction, and its sign is not reproducible. What is new and holds: 7RZJ,
> 7S8A and 7S8E are byte-identical inputs, so this file's n is smaller than it
> looks; Mol-1 predicts E7P and SEP identically; and the deposits of this
> peptide disagree among themselves by 0.74-0.89 A, as much as the model's
> move, so they cannot grade its direction. Read that file for the current
> numbers and the counting rules.

The open question left by `RESULT_engine_response_ordering.md` — does Mol-1's large response go in the *right direction*? — is **not** answered here, though this file claimed it was. It moves a great deal; the direction is undetermined at this n, and the deposits of the most-moved peptide disagree among themselves by as much as the move. See the banner above.

This is the sharpest form of the project's thesis and it is more defensible than either version that came before.

## Why the earlier run said "no deposit loaded"

Operator error, not a code defect: I passed `--structures data/processed_full/structures`, which is **empty**. The deposits live in `data/processed/structures` (1,084 records), which is what `fold_fit_gate.py` has always used. Re-run with the correct path, every record loads.

## The measurement

Peptide CA RMSD against the deposit, superposed on the 180 α1/α2 CA frame, 15 samples per arm, groove gated at 0.21–0.39 Å. Both arms are scored against the **same** deposit, and that deposit carries the real modification. So if a model uses the chemistry correctly, the `_mod` arm — the one given the correct input — should fit **better** than `_nomod`, where the modification has been stripped.

**Δ = nomod − mod. Positive means correct chemistry helped.**

| record | mod | nomod | Δ | |
| --- | ---: | ---: | ---: | --- |
| 7s79 | **0.372** | 1.042 | **+0.670** | helped |
| 7dyn | **0.724** | 0.924 | **+0.200** | helped |
| 7cir | 2.841 | 2.897 | +0.056 | helped, negligible |
| 7cis | 0.903 | **0.712** | **−0.191** | **hurt** |
| 7s8a | 0.963 | **0.361** | **−0.602** | **hurt** |
| | | | **mean +0.027** | |

Yardstick records, which carry no modification in either arm, confirm the measurement is sound:

| record | mod | nomod | Δ |
| --- | ---: | ---: | ---: |
| 7s8f | 0.322 | 0.338 | +0.016 |
| 7rzd | 0.982 | 0.990 | +0.008 |
| 7ciq | 2.683 | 2.680 | −0.003 |
| | | | **mean +0.007** |

## What this means

**3 of 5 modified records improve, 2 of 5 degrade, and the magnitudes cancel.** The mean benefit of giving Mol-1 the correct chemistry is **+0.027 Å**, against **+0.007 Å** for records where the two inputs are identical. Those are indistinguishable. The two largest effects point in opposite directions and are nearly equal: 7s79 gains 0.670 Å, 7s8a loses 0.602 Å.

So **a large response and a correct response are different things**, and Mol-1 separates them cleanly. It is not ignoring the phosphate — it moves 2.3–10.9× its sampler noise when it sees one, which is unambiguous. But that motion carries no net accuracy. It is sensitivity without competence.

That reframes the project's claim into its strongest form:

- **Boltz-class models ignore the modification.** The naming channel is empty: Boltz-1 v1.0.0, Boltz-2 v2.2.1 and Chai-1 each name exactly 1 of 1,817 non-standard peptide-linking residues (`RESULT_ptm_census.md`, verified in a local clone).
- **Mol-1 does not ignore it, and still gets no benefit from it.** It responds strongly and the response is directionally unreliable.
- So the useful claim is not "nobody looks at PTMs." It is **"nobody has shown they use PTM identity to predict better,"** which survives both the census and Mol-1.

## Limits, stated plainly

- **5 modified records.** This is a direction, not a rate, and with 3–2 splits a handful more records could move it. It cannot support a claim stronger than "no net benefit detected."
- **Two records are badly predicted regardless.** 7ciq and 7cir sit at 2.68–2.90 Å in *every* arm including the yardstick, so 7cir's +0.056 Å is noise on a bad prediction and should not be counted as evidence either way. Excluding it leaves 2 helped, 2 hurt.
- **This measures accuracy, not mechanism.** It does not show *why* the response is uninformative — whether Mol-1 encodes the modification and misuses it, or perturbs its input representation in a way that merely adds variance. Distinguishing those needs Mol-1 internals, which we do not have.
- **Single checkpoint, MSA arms only.** Not tested MSA-free, where Protenix base collapses entirely.

## The one-line version

Mol-1 moves 2.3–10.9× its own sampler noise when a phosphate appears, and gains **0.027 Å** of accuracy for it — against **0.007 Å** on records where nothing changed. The field's problem is not that models cannot see PTMs. It is that seeing them has not yet been shown to help.
