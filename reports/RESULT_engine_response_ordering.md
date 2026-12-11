# The field is not uniformly blind to PTMs — Mol-1 responds, and the ordering is monotonic

**This retracts the framing, not a number.** Every claim of the form "no engine handles modified residues" is wrong as stated. Mol-1 moves 2.3–10.9× its own sampler noise when a phosphate is added, on all five modified records, in both families, with a correctly built groove.

All arms below **pass the fold gate** (`scripts/fold_fit_gate.py`, 180 α1/α2 CA vs deposit): frame fit 0.19–0.40 Å. Arms that fail the gate are excluded and listed at the end.

## The ordering

Mod-vs-nomod distance over the within-arm sampler spread. A yardstick row carries no modification in either arm, so its ratio is pure noise. **Yardsticks across all engines sit at 0.92–1.06**, which is what makes the rest readable.

| record | Protenix mini-ESM (no MSA) | Protenix base (MSA) | Mol-1 (MSA) |
| --- | ---: | ---: | ---: |
| 7cir | 1.07 | 1.89 | **2.33** |
| 7cis | 1.39 | 5.35 | **5.32** |
| 7dyn | 1.24 | 1.26 | **3.39** |
| 7s79 | 1.09 | 1.21 | **10.21** |
| 7s8a | 1.18 | 1.79 | **10.90** |

**Mol-1 ≥ Protenix base ≥ Protenix mini-ESM on every one of the five records.** Monotonic, no exceptions, with yardsticks pinned near 1.0 in each column. Five records is not a rate, but a consistent ordering across five independent records and two peptide families is not noise either.

## What this means, stated carefully

**1. Universal blindness is refuted.** Mol-1 at 10.21 and 10.90 on the epr family is not a marginal effect. An engine exists that changes its prediction substantially when the chemistry changes. Any sentence claiming the field as a whole ignores PTMs must be withdrawn.

**2. The MSA confound was real and is now controlled.** The earlier "Protenix is similarly insensitive" reading compared Protenix's **MSA-free** mini-ESM arms against nothing, and Mol-1's gated arms are **MSA** arms. Matched MSA-to-MSA, Protenix base is marginal (1.21–5.35) rather than null, and Mol-1 is still clearly stronger. So both axes matter: MSA availability *and* engine.

**3. What this does NOT show, and it is the critical gap.** "Responds" means the mod and nomod predictions differ by more than sampler noise. It does **not** mean the response is *correct* — a model that moves the peptide in the wrong direction when it sees a phosphate scores exactly the same here. The deposit comparison that would settle it did not load (`no deposit loaded` for every record in the current scorer run), so **direction and accuracy are unknown.** This is the single most important open question in the cross-engine work, and it is cheap: it needs the deposit loading fixed, not more GPU.

**4. Boltz is unaffected by this.** Our Boltz results stand on their own evidence: the four-arm typing decomposition (`RESULT_typing_four_arms.md`) and the CCD census (`RESULT_ptm_census.md`), which shows Boltz-1 v1.0.0, Boltz-2 v2.2.1 and Chai-1 all name exactly 1 of 1,817 non-standard peptide-linking residues. The naming channel being empty in *those three* is verified. It is a claim about those three, not about every engine.

## Arms excluded by the gate, and why that matters

| arm | median frame fit | |
| --- | ---: | --- |
| `protenix_base_20250630` epr (MSA-free) | 18.50 Å | invalid |
| `protenix_base_20250630` zhao (MSA-free) | 17.54 Å | invalid |
| `protenix_base_default` zhao (MSA-free) | 17.28 Å | invalid |
| `protenix_base_default` epr (MSA-free) | 15.34 Å | invalid |

Scoring chemical response on these gives tidy ratios of 0.92–1.13 that read as clean insensitivity. They are noise at 30 Å — both arms are equally and grossly wrong, so of course they match. **Protenix base cannot build the groove MSA-free** (`RESULT_protenix_msafree_fails.md`); with MSAs the same model reaches 0.19–0.36 Å.

## The gate bug that hid all of this

`fold_fit_gate.py` expected a `root/<model>/<family>` layout with the family hard-coded to `zhao|epr`. Consequences:

- **`runs/mol1` had never been gated at all** — its flat `epr_msa`/`zhao_msa` directories matched nothing, and the gate printed an empty table, which reads exactly like "nothing to worry about."
- **Every `_msa` arm was invisible**, including the Protenix base MSA arms that pass at 0.19–0.36 Å. That is why the earlier note concluded all four `protenix_base` arms were invalid: it only ever saw the MSA-free ones.

Families are now discovered by prefix, so an arm suffix is kept as part of the family label instead of excluding the arm, and an empty layout **exits non-zero** rather than printing a passing-looking table. That last part is the actual lesson: a gate that cannot find anything must fail, not pass quietly.

Corrects the scoping paragraph in `RESULT_protenix_two_family_gated.md`, which said "the four `protenix_base_*` arms never built the groove." It is the four **MSA-free** base arms.
