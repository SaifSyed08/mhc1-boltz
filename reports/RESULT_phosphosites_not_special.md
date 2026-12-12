# Phosphosites are not conformationally special — position 4 of the groove is

2026-12-12. A census of **every phosphopeptide–MHC-I structure in the PDB**, plus
a position-matched control set of **129 unique non-phospho 9-mer epitopes**.
No GPU; crystallography only.

**Headline: a tempting claim died on its own control, and the control was run
before any predictions were made.** Phosphorylated residues *do* sit in a
backbone region far from where ordinary peptide residues sit — but so do ordinary
residues **at the same groove position**. Phosphorylation adds nothing detectable.

## The census

Two PDB searches were each leaky and had to be unioned: filtering on
"histocompatibility" **misses 7DYN**, which names its heavy chain "MHC class I
antigen", while filtering on beta-2-microglobulin misses others. Union, minus
three false positives (14-3-3 sigma and F-box complexes that contain a
phosphopeptide but no MHC):

**17 structures, 14 unique peptide sequences, 19 phosphosites — all
phosphoserine.** No TPO or PTR site survives in a pMHC-I structure, so everything
below concerns SEP only.

| | |
|---|---|
| sites at peptide position 4 | **17 / 19** |
| sites followed by proline | 8 / 19 |
| non-pre-Pro sites | 11 / 19, **every one at position 4** |

That last row is the confound that decided the result.

## Step 1 — the effect that looked real

Distance in (φ,ψ) from polyproline II (−75, +145), phosphosites vs ordinary
peptide residues **in the same structures**, restricted to non-pre-Pro and
clustered by unique peptide (3 structures share EPRSPSHSM, 3 more the RRFSRSPIRR
family, so structures are not independent):

| | n | median | mean |
|---|---:|---:|---:|
| phosphosites | 11 sites / 9 peptides | **132.5°** | 124.4° |
| ordinary peptide residues | 102 | 18.8° | 33.6° |

Paired within peptide: **+88.7° in 9/9 peptides**, exact sign test p = 0.0039,
sign-flip permutation p = 0.0039, cluster bootstrap 95% CI **[+64.2, +114.6]**.
And **0 of 11** phosphosites lie within 30° of PPII against 68% of 102 controls
(Fisher p = 0.001).

Pre-proline turned out to be an **effect modifier, not a confound**: proline pins
ψ near the ordinary value, so pre-Pro phosphosites look normal (median 13.6°, 75%
within 30°) while non-pre-Pro ones are displaced (median 132.5°, 0% within 30°);
phospho-only pre-Pro vs not, p = 0.0002. That is why the EPR series
(EPRSPSHSM, all pre-Pro) had looked "canonical" and misled an earlier report.

## Step 2 — the control that killed it

Every non-pre-Pro phosphosite is at **position 4**, which is the solvent-exposed
central bulge and the least anchored position in the groove. So step 1 compared
P4 against *other positions*. The matched comparison is P4 against **P4 of
ordinary epitopes**: 129 unique non-phospho 9-mer sequences from pMHC-I structures
at ≤ 2.0 Å, same non-pre-Pro restriction.

| | n (unique peptides) | median d(PPII) | mean | ≤30° |
|---|---:|---:|---:|---:|
| **phospho** P4 | 9 | 142.6° | 126.8° | **0/9** |
| **ordinary** P4 | 129 | **150.5°** | 120.1° | 16% |

**Difference +6.6°, permutation p = 0.75.** Ordinary position-4 residues are if
anything *more* displaced than phosphosites. **70% of ordinary P4s are at least as
far from PPII as the least-displaced phosphosite.**

So the claim collapses: there is no phospho-specific conformation here. What there
is, is a property of the position.

## What actually stands

**Position 4 of an MHC-I 9-mer is conformationally free.** Across 129 unique
epitopes its ψ has **R = 0.399** — essentially spanning the circle — against
R = 0.835 for other peptide positions, with a centre at (−86.8, +1.1), **144°
from PPII**, and only 16% of instances within 30° of PPII. P4 is not merely
variable; as a population it sits in a *different* region from the rest of the
peptide, and it is heterogeneous there.

**This also corrects a framing in the audit that retracted the earlier report.**
That audit established that 84.2% of peptide residues lie within 20° of
(−64, +148) ≈ PPII, and concluded any error pointing there was generic. True
*averaged over positions* — but **position 4 is the exception**, and both the
retracted claim and its refutation were measured against an all-positions
background. **The correct null for a claim about P4 is other P4s.**

## Consequences

- 7DYN's P4 crystal conformation (−131.2, +25.0) is **unremarkable for a P4**, not
  an outlier kink. The entire "the crystal shows something nature rarely does"
  framing is wrong, for a second and independent reason.
- Whatever the model is doing wrong at P4, it is **not phospho-specific**, so it
  should be visible across ordinary pMHC-I. That is testable for free on
  predictions already on disk, and is being measured.
- The pre-registered slope test (`PREREGISTRATION_phosphosite_prior.md`) remains
  valid and is now the interesting question, but it must be described as a claim
  about **position 4**, not about phosphorylation.

## Not claimed

- 19 sites, 14 unique peptides, **all SEP**; nothing here covers TPO or PTR.
- Controls are 9-mers at ≤2.0 Å; phospho structures include 9–11-mers at up to
  2.2 Å, so length and resolution are not matched. The two medians differ by 6.6°
  against a within-group spread of ~60°, so matching is unlikely to rescue the
  effect, but it was not done.
- Crystal conformations only. No statement here about prediction accuracy.
- Pre-Pro control stratum is n=4 and is not relied on.

## Traps this produced

- **The right null is position-matched.** A peptide-wide background hid a
  position-specific effect and would have supported a phospho claim that is false.
- **Do not reimplement a dihedral routine.** A hand-rolled torsion function
  written for this census returned values that looked entirely plausible — every
  residue near φ −100 / ψ +30 — but were wrong. It was caught only because 7DYN
  P4 had a known value from two independent sources. `scripts/backbone.py`
  already had a verified implementation; use `gemmi.calculate_dihedral` or that.
- **Two PDB text searches can each be leaky in different ways.** Union them and
  verify a known member is present before trusting a census.
