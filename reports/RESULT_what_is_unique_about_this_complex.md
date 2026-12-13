# What is unique about this complex, and how much of "the error" is the crystal's own uncertainty

Asked whether anything specific to this peptide–MHC complex could explain the
error levels. Six things, three from the literature and three measured here.
Together they put a floor under the phosphate error that no model can cross.

## The phosphate's position is NOT well determined in the deposits

Measured straight out of the CIFs — B-factors and occupancies of the phosphate
atoms (P, O1P/O2P/O3P) against each structure's own mean B:

| entry | resolution | phosphate B (range, mean) | vs structure mean | occupancy |
|---|---:|---|---:|---|
| 7CIQ *(unphospho)* | **1.59 Å** | — | — | — |
| 7CIR | 1.81 Å | 43.6–50.5, **46.7** | **1.9×** | 1.00 |
| 7CIS | 2.10 Å | 54.0–79.5, **64.2** | **1.9×** | 1.00 |
| **7DYN** *(our target)* | **2.00 Å** | **32.8–86.4, 59.3** | **2.1×** | 1.00 |
| 7RZJ | 1.80 Å | 13.2–40.5, 28.0 | 0.9× | **0.20–0.80** |
| 7S8A | 2.10 Å | 33.9–45.1, 41.1 | 1.2× | 1.00 |
| 7S8E | 1.60 Å | 24.6–39.3, 32.8 | 1.2× | **0.30–0.70** |

Two things follow.

**1. For 7DYN, the atoms we score against carry B-factors twice the structure's
own mean.** Converting with u = √(B/8π²):

| | B | RMS positional uncertainty |
|---|---:|---:|
| 7DYN structure mean | 27.9 | 0.59 Å |
| 7DYN phosphate, min | 32.8 | 0.64 Å |
| **7DYN phosphate, mean** | **59.3** | **0.87 Å** |
| **7DYN phosphate, worst atom** | **86.4** | **1.05 Å** |

So the reference position for the phosphate is itself uncertain by roughly
**0.9–1.0 Å RMS.** Our measured phosphorus error is 2.87 Å, so this does not
explain it away — but it does mean **a large part of the last ~1 Å is not
recoverable in principle**, and it makes the "0.289 Å reachable" figure from the
torsion scan meaningless as a target: it is well below the resolution of the
answer.

**2. Two deposits model the phosphate at FRACTIONAL OCCUPANCY** — 7RZJ at
0.20–0.80 and 7S8E at 0.30–0.70. The crystallographers modelled the group in
**more than one position**. For those entries there is no single correct
conformation to predict, which is a different problem from predicting one
badly, and it bears directly on the framing of this whole project.

## Three facts from the literature

The deposition paper is Zhao et al., *iScience* 2022;25(4):104013,
"Phosphosite-dependent presentation of dual phosphorylated peptides by MHC class
I molecules". The peptide is **SON** (`RRFSRSPIRR`, "RR10"), from the SON
DNA-binding protein, on **HLA-B\*27:05**.

1. **The authors report no significant structural difference between SON and
   singly-phosphorylated pSON.** That matches what I measured independently: the
   P4 backbone moves 0.23–0.30 Å by every reference pair. The thing this project
   is named after is, for single P4 phosphorylation, something the depositors
   themselves say is not there.
2. **P6 phosphorylation modulates how the P4 phosphate binds B27.** A review of
   this work states the P6 site influences the P4 binding mode. That is
   independent support for the P4/P6 cross-talk this project kept running into,
   and for P6 being the consequential site.
3. **The doubly-phosphorylated peptide binds much more weakly than wild type.**
   A weaker complex is a more dynamic one, which is consistent with the
   2× phosphate B-factors above and with `sep4_sep6` being the arm the model
   cannot build (15–18 of 20 samples with a severe peptide-bond defect).

## Three things that are unusual about the complex itself

4. **It is a 10-mer.** Most class I ligands are 9-mers, which lie flat with P2
   and P9 anchored. A 10-mer has an extra residue to accommodate and must bulge
   centrally — **at P5–P7, exactly where the state response and the model's
   failure both sit.** The bulge is the least groove-templated part of the
   structure.
5. **It is extremely basic**: `RRFSRSPIRR` carries **five arginines** (P1, P2,
   P5, P9, P10) in ten residues. Adding two phosphates to a +5 peptide is a
   large charge redistribution in a confined pocket, and the model has no
   explicit electrostatics.
6. **HLA-B\*27:05 is an atypical allele** — the ankylosing-spondylitis allele,
   with a B pocket that demands an arginine at P2 and is known for presenting
   longer, bulged ligands. It is not a representative groove.

## What this changes

- **A floor exists on the phosphate error and it is ~0.9 Å**, from the reference
  structure's own uncertainty. Reporting "2.87 Å error" without it overstates
  how much is addressable.
- **The goal metric already had a floor from crystal form** (same-state pairs
  0.287–0.870 Å peptide Cα). Now the phosphate has one too, from B-factors.
  Both floors need to travel with every number.
- **For 7RZJ and 7S8E there may be no single answer at all** — the phosphate is
  deposited at partial occupancy.
- **The choice of system amplifies everything**: a weakly-binding, doubly
  modified, highly charged 10-mer on an atypical allele, with a central bulge
  precisely where the model fails. This is close to a worst case, which is worth
  saying plainly rather than presenting the family as representative.

## Limits
- **B-factors conflate thermal motion, static disorder and model error**, and
  u = √(B/8π²) is an isotropic approximation, not a hard error bar. The ~0.9 Å
  figure is an order-of-magnitude statement about how well the atom is pinned,
  not a confidence interval.
- Resolutions were parsed from `_refine.ls_d_res_high`; 7CIQ at 1.59 Å matches
  the value reported independently by histo.fyi, which is a check on the parse.
- Points 1–3 come from the deposition paper and secondary reviews of it, not
  from the primary binding data, which I did not obtain.
- Points 4–6 are standard structural immunology, not findings of this work.
