# RETRACTED AND REPLACED: the single-phosphate backbone defect is a known bug with an existing fix

**The earlier version of this report claimed "phosphorylation itself breaks the
peptide backbone, dose-dependently" with 42–51% defect rates for one phosphate and
98.8% for two. That claim is withdrawn.** It pooled four experimental conditions
with wildly different defect rates, and the dominant one has a known cause and a
patch already sitting in this repository.

## What went wrong in the measurement

`scripts/check_chem_validity.py` was run on `runs/chem_p6`, which is a **parent**
directory containing four condition subdirectories — `s1212_off`,
`s1212_leaving`, `s1212_prune`, `s1212_treatment`. The checker aggregated across
all of them, so every reported rate was an average over conditions that differ by
an order of magnitude. This is the exact failure the project's own hygiene rule
warns about: *read the condition from the provenance stamp, not from the path you
happened to point at.*

## The corrected numbers, per condition

| arm | `s1212_off` (bug present) | `s1212_leaving` (**fix on**) | `s1212_prune` | `s1212_treatment` |
|---|---:|---:|---:|---:|
| `sep4` — one phosphate | **3/20 (85% defective)** | **18/20 (10%)** | 18/20 (10%) | 0/20, phosphate DETACHED |
| `sep4_sep6` — two | 0/20 (100%) | 1/20 (95%) | 0/20 (100%) | 0/20, DETACHED |
| `sep6` | — | — | — | 0/20, DETACHED |
| `ala4_ala6`, `ala6`, `asp4`, `asp6`, `none` | 20/20 clean | 20/20 clean | 20/20 clean | 20/20 clean |

## What is actually true

**1. The single-phosphate backbone defect is overwhelmingly the known
leaving-atom bug, and the existing patch fixes it: 85% → 10% defective.**
`patches/drop_leaving_atoms.py` documents the cause — Boltz-1 v1.0.0 builds a
non-canonical residue from its CCD entry, which is a *free molecule* carrying the
atoms that leave on polymerisation (`OXT`, `H2`, `HXT` for SEP/TPO/PTR) — and
ports the upstream fix (`1e72e12`, `700826c`, PR #349). Its header already
records the symptom as `C(i)–N(i+1)` stretched to **1.46–1.59 Å**, which is the
range I "discovered." **This is not a new finding. It is a known bug, diagnosed in
this repository before I measured it.**

**2. The patch is `BOLTZ_DROP_LEAVING_ATOMS=1` and defaults to OFF.** So most
phospho predictions in this project were made with chemically broken geometry.
That is worth knowing and is the one genuinely useful consequence here.

**3. A residual ~10% defect survives the fix.** Small, real, unexplained.

**4. The double-phosphate arm is NOT rescued — 0/20 and 1/20.** The fix removes
the leaving atoms and the two-phosphate peptide is still unbuildable. This is a
separate, unexplained failure and the only part of the original claim that
survives intact.

**5. Every unmodified and mimic control is 20/20 clean in all four conditions.**
The contrast with modified residues is real; its *magnitude* was inflated roughly
eightfold by pooling.

## What this does and does not touch

**Does not touch the direction result.** That was measured on the
training/evaluation path, which loads preprocessed `.npz` files. A deposited SEP
there carries exactly `N CA CB OG C O P O1P O2P O3P` — **verified, no OXT** — so
the leaving-atom bug cannot reach it. `reports/RESULT_direction_is_absent.md`
stands.

**Does touch** `reports/LEDGER_every_direction.md`, whose `sep4_sep6` row and
potentials-ON commentary were built on the pooled figures, and any statement that
"phosphorylation breaks the backbone" as a property of the model rather than of an
unpatched build.

## The experiment this now demands
Re-run the chemistry arms with `BOLTZ_DROP_LEAVING_ATOMS=1` as the default and
re-derive every phospho conclusion on chemically valid structures. Roughly half
the single-phospho structures underlying earlier conclusions were invalid, and the
cheap fix was available the whole time.
