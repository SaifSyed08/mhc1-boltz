# Phosphorylation itself breaks the peptide backbone, dose-dependently — and no unmodified control does

**STATUS: PENDING INDEPENDENT AUDIT.** The measurement comes from the already-audited
`scripts/check_chem_validity.py`; the dose framing and the Fisher tests below are new
and have not yet been checked by anyone but me. Do not present until the audit returns.

## The result

Backbone peptide-bond length at the modified residue, in predictions that already
existed. Acceptance window 1.20–1.45 Å (a real peptide C–N is ~1.33 Å).

| arm | phosphates | intact | **% defective** | matched control, same position | control | Fisher p |
|---|---:|---:|---:|---|---:|---:|
| `sep4` | 1 (P4) | 39/80 | **51.2%** | `asp4` | 0.0% | 3.3e-13 |
| `sep6` | 1 (P6) | 46/80 | **42.5%** | `ala6` | 0.0% | 1.4e-10 |
| `tpo4` | 1 (P4) | 35/60 | **41.7%** | `asp4` | 0.0% | 2.5e-09 |
| `sep4_sep6` | 2 | 1/80 | **98.8%** | `ala4_ala6` | 0.0% | 6.4e-36 |

**All nine unmodified and mimic arms are perfectly clean — 0 defects in 560 structures:**
`ala4 ala4_ala6 ala6 asn6 asp4 asp6 glu4 glu6 none`.

**Dose response: 0 phosphates → 0.0% · 1 phosphate → 42–51% · 2 phosphates → 98.8%.**

The violations sit at exactly the modified residue's own peptide bond — `C4–N5` for
`sep4`/`tpo4`, `C6–N7` for `sep6`, both for `sep4_sep6`.

## Why this is a mechanism and not just a defect count

The controls are the strongest part. `asp4`, `ala6`, `ala4_ala6` are substitutions at
the *same positions*, through the *same pipeline*, with the *same sampling budget* —
and they are flawless. Aspartate is a charged side chain of similar size at the same
site. What distinguishes the broken arms is not charge, not size, not position, and
not sampling: it is **being a modified residue**.

That is corroborated upstream and independently of us. Verified in source this session:

* **Boltz-2 tokenises a modified residue at RESIDUE level** — `boltz2.py`:
  `# Modified residues in Boltz-2 are tokenized at residue level` → `res_type =
  get_unk_token(chain)`. Boltz-1 is per-atom (`boltz.py:135`).
* Boltz **#518** (maintainer): modified polymer residues use the residue-level path
  while ligands use the atom-level path, and the ligand path *"preserved internal
  geometry much better"*; a clean fix *"likely requires retraining."*
* Boltz **#704**: *"the chain is physically severed through the backbone"* —
  C(n)–C–N(n+1) at **2.94 Å** against ~1.33 Å expected, for a different modification.
* Boltz **#350**: the same residue as a *ligand* predicts correctly; as a
  `modifications` entry it is *"completely mangled."*

So the project's own phospho-specific defect is one instance of a documented,
maintainer-acknowledged, modification-general failure — and our data gives it a
controlled dose-response that no issue report has.

## What it changes about everything else here

**The phosphate-placement failure may be downstream of a broken backbone.** Roughly
half of single-phospho samples carry a distorted bond at the modified residue. An
error measured on a peptide whose backbone is locally wrong is not cleanly a
conformational-preference error. **Every phospho figure in this project must be
re-filtered on backbone integrity before it is believed**, and the `sep4_sep6` arm is
unusable at 1/80.

It also predicts where the model fails without running it: wherever a modification
sits, local geometry degrades, and more modifications degrade it further.

## Honest limits
* The violations are **distortions, not severances** — 1.04–1.62 Å, not #704's 2.94 Å.
  The window is 1.20–1.45; `sep6`'s worst are 1.556–1.617. Real, moderate, not catastrophic.
* Single sequence (no MSA) for these arms, 7DYN groove only, one allele.
* 1.20–1.45 Å is a chosen window. The result survives any reasonable widening, since
  the controls are at **zero**, but the exact percentages move with it.
* Predictions were made with Boltz-1 (per-atom), yet the defect appears anyway — so
  residue-level tokenisation **cannot be the whole explanation**. That is an open
  inconsistency and must not be papered over: the Boltz-2 mechanism is the best
  available story, not a demonstrated cause here.
* This measures geometry, not conformational accuracy. It does not by itself show
  that fixing geometry fixes the conformation.

## The experiment it points to
Decompose the phosphate into a **covalently bonded ligand chain** — peptide keeps a
standard `SER` at P4/P6, phosphate added as a separate chain bonded to `OG`. That puts
the phosphate on the atom-level ligand path (#518: *"preserved internal geometry much
better"*), restores a real residue identity and a valid backbone frame, and makes the
bond **inter-chain**, so the restraint tooling that already works here applies to it.
Hours, YAML only, no training.
