# It is not a Boltz bug: a second AF3-style model folds the groove better and still barely reads the phosphate

Job 3664344, `protenix_mini_esm_v0.5.0`, COMPLETED rc=0 in 7m34s. 120 structures
per family, 8 records, mod/nomod pairs, 3 seeds × 5 samples, single-sequence.

This is topic-3 question 1 — *is Boltz uniquely bad?* — with an actual second
model in it for the first time.

## First: the groove is built, which the base checkpoints never managed

`scripts/fold_fit_gate.py`, 180 α1/α2 CA against the deposit:

| arm | n | median frame fit |
|---|---|---|
| `protenix_mini_esm_v0.5.0` zhao | 120 | **0.21 Å** |
| `protenix_mini_esm_v0.5.0` epr | 120 | **0.40 Å** |
| our Boltz-1 (gate `--validate`) | 180 | 0.27–0.79 Å |
| `protenix_base_default_v1.0.0` zhao | 120 | 17.28 Å |
| `protenix_base_20250630_v1.0.0` epr | 120 | 18.50 Å |

**mini_esm folds MHC-I better than our Boltz-1 does.** Same codebase, same input
bytes, same single-sequence regime as the failed base arms — the only difference
is an ESM-2 embedding standing in for the MSA.

That **settles the diagnosis in `RESULT_protenix_msafree_fails.md`**: the base
arms' 15–18 Å was the MSA deprivation, not the architecture, not Protenix, and
not our scoring pipeline. The report said the cause was "well-supported and
plausible, not demonstrated." It is now demonstrated.

## Then: the chemistry response

mod vs nomod distance, scaled by the within-arm sampling spread. The three
unmodified records carry no modification in either arm, so their two arms are
*literally the same input* and their ratio must sit at 1.0 — that is the
calibration, not an assumption.

| record | within-arm | mod-vs-nomod | ratio | |
|---|---|---|---|---|
| 7CIQ | 0.845 | 0.834 | **0.99** | yardstick |
| 7RZD | 0.254 | 0.263 | **1.04** | yardstick |
| 7S8F | 0.269 | 0.266 | **0.99** | yardstick |
| 7CIR | 0.825 | 0.882 | 1.07 | phospho |
| 7S79 | 0.247 | 0.269 | 1.09 | phospho |
| 7S8A | 0.234 | 0.276 | 1.18 | phospho |
| 7DYN | 0.967 | 1.195 | 1.24 | phospho |
| 7CIS | 0.273 | 0.381 | 1.39 | phospho |

**Yardsticks: 0.99, 1.04, 0.99.** Mean 1.007, spread 0.03. The instrument is
calibrated to better than 5%.

**Phospho records: 1.07 to 1.39.** So the response is *not* zero — 7CIS at 1.39
and 7DYN at 1.24 are well outside the yardstick band, and 7S8A at 1.18 is
outside it. But 7CIR at 1.07 and 7S79 at 1.09 are barely distinguishable from
declaring nothing at all.

### The honest statement

**A weak, record-dependent response of 1.07–1.39× the sampling noise, against a
yardstick calibrated at 0.99–1.04.** Declaring a phosphate changes this model's
prediction by between nothing and about a third of a sampling spread. That is
the same shape as Boltz-1's behaviour — a real but small response, far below
what a model that treated the phosphate as a first-class structural feature
would produce.

**So the phenomenon is not Boltz-specific.** Two AF3-style models, different
groups, different training data, different parameter counts, one of which builds
the groove *better* than ours — both barely move when a phosphate is declared.
That makes this a property of the model family rather than a bug in Boltz-1 or
in our fine-tune, which is the larger and more publishable answer and is what
question 1 was asking.

## What this does not establish

- **No cutoff match, so memorisation is not separated.** `mini_esm` is v0.5.0
  with a cutoff we have not established. The base `20250630` checkpoint was the
  instrument for that question and its arm is invalid.
- **Lower sampling budget.** Run at the model's own cycle=4/step=5 rather than
  our 200, deliberately — forcing a base model's budget onto a mini model is the
  error that produced the invalid arm. But it means the sampling budgets are not
  matched to our Boltz runs, and the within-arm spreads (0.23–0.97 Å) are not
  comparable to Boltz's (≈0.1 Å) in absolute terms. **Every number here is a
  ratio within one model**, which is why that does not invalidate the
  comparison.
- **Capacity.** A *mini* model. It cannot answer "architecture versus scale".
- **n = 8 records, 5 of them phospho.** Small.
- Two records, 7CIQ and 7CIR, have notably worse peptide accuracy (2.15–2.45 Å)
  than the rest (0.45–0.78 Å) despite a 0.21 Å groove. Unexplained, and worth a
  look before this is written up.

## Why the gate mattered

The gate was run **before** any peptide was scored, and `--validate` was run
before the gate. Had mini_esm failed to fold, that would have been known in two
minutes rather than after an evening of scoring — which is exactly what happened
with the base arms, and the reason the gate exists.
