# Pre-registration: does Boltz-1 ignore phosphosite backbone conformation?

Written **2026-12-12, before any of the predictions it describes exist.** Committed
ahead of the run so the analysis cannot be chosen after seeing the answer. Three
claims died today because the analysis was picked to fit the data
(`RESULT_epr_p4_phi_conserved.md`, and the resolution section of
`RESULT_conditioning_content.md`); this is the response to that.

## The hypothesis

Boltz-1 places a phosphorylated peptide residue in the conformation ordinary
peptide residues occupy, **largely independent of the conformation the crystal
shows.** If true, apparent successes on phosphopeptides are prior-matching: the
model is right when the site happens to sit where ordinary residues sit, and
wrong otherwise.

This is the surviving, reframed form of a claim whose first version was retracted.
That version asserted the error pointed at a "canonical phospho conformation"; an
audit showed that referent was **generic PPII** and the headline was the median
outcome of the correct null. What is new here is a population, a position-matched
control, and a prediction fixed in advance.

## The measurement, fixed now

Set: the 17 phosphopeptide–MHC-I structures in the PDB (union of two leaky
searches, false positives removed), **19 phosphosites, all phosphoserine**.
Prediction config: `prune` with potentials ON — the configuration already
established as best (`RESULT_typing_detaches_phosphate.md`), n=10 per structure,
no restraints and no crystal-derived input of any kind.

**Primary test — the slope.** Regress predicted ψ at the phosphosite on crystal ψ
at the phosphosite, across all 19 sites, circular residuals.

- **slope ≈ 0** → the model ignores the crystal conformation. Prior dominance.
- **slope ≈ 1** → the model tracks the real conformation. Hypothesis dead.
- Pre-registered threshold: **the hypothesis survives only if the 95% CI on the
  slope excludes 0.5**, and is falsified if that CI includes 1.0.

**Secondary test — the stratum contrast.** Phosphosites split by whether the next
residue is proline, which pins ψ near the ordinary value and so predicts
*success*:

- predicted: mean |ψ_pred − ψ_crystal| **> 60°** at the 11 non-pre-Pro sites and
  **< 30°** at the 8 pre-Pro sites;
- the same split applied to the phosphate P-atom error must put non-pre-Pro sites
  worse, by a within-structure paired test.

**Tertiary — where the predictions land.** Predicted (φ,ψ) at non-pre-Pro
phosphosites should fall nearer the *ordinary* P4 centre than the crystal
phosphosite centre, by angular distance, in a majority of the 11.

## Fixed in advance, so it cannot be chosen later

- **Unit of analysis: the unique peptide sequence, not the structure.** Three
  structures share EPRSPSHSM and three more share the RRFSRSPIRR family; treating
  17 structures as independent inflates n. Clustered bootstrap and within-peptide
  pairing.
- **Circular statistics throughout, and R reported with every circular mean.** A
  mean with R < 0.8 is reported as "heterogeneous" and no conformation is named.
  Violating this rule is what broke the retracted report.
- **Empirical null, not uniform.** Any directional claim is tested against error
  directions drawn from the observed peptide-residue distribution in these same
  structures — the null that refuted the earlier version — never a uniform one.
- **Holm correction across the three tests.** No single rung is quoted as the
  result if it does not survive.
- Dihedrals via `gemmi.calculate_dihedral`, validated against 7DYN P4
  (−131.2, +25.0) and P6 (−64.8, +130.6). **A hand-rolled replacement produced
  plausible-looking but wrong values during this very census** and was caught only
  because a known answer existed; no reimplementation will be used.

## What would make this uninteresting

If the position-matched control now running shows that **ordinary** P4 residues
are also displaced from PPII, then "phosphosites sit in an unusual conformation"
collapses into "position 4 of the groove is conformationally variable", and the
interesting part of this pre-registration is void — the slope test would still
measure prior dominance, but it would say nothing about phosphorylation. That
control was run **before** the predictions, deliberately.

## What it would mean if it holds

A blind, restraint-free, multi-record statement of when this model can be trusted
on a phosphopeptide and when it cannot — which is the thing the conditioning line
cannot provide, because those restraints are crystal-derived. It would also make
7DYN representative rather than pathological, so the n=1 work to date describes a
population.
