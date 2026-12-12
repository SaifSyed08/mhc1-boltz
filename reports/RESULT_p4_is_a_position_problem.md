> **REASONING CORRECTED, same day — see `RESULT_the_metric_artifact.md`.**
> The conclusion that 7DYN's P4 is unremarkable survives, but the argument given
> here is wrong: it rests on **ψ** (31.2° vs a population median of 29.0°) while
> the quantity this project actually quotes for 7DYN is the **phosphorus atom**
> error. The like-for-like comparison is distal-atom to distal-atom, and on that
> basis 7DYN sits at the **60th percentile** of ordinary P4 distal errors
> (2.359 Å against a median of 2.154 Å, n=58). Separately, 7DYN's P4 **Cα error
> is 0.481 Å against an ordinary median of 0.813 Å** — better, not typical. The
> spread, slope and bias sections below are backbone-only and frame-free and are
> unaffected.

# P4 is a position problem, not a phosphate problem — and stock Boltz-1 is better at it than we assumed

2026-12-12. **Stock Boltz-1** (`boltz1_conf.ckpt`, not our fine-tune), 58 ordinary
9-mer pMHC-I structures from the val99 set, 20 samples each. Coordinates were
already on disk (`runs/eval_val99/bon_coords_s1`); **no GPU was used.**

This tests the hypothesis pre-registered in
`PREREGISTRATION_phosphosite_prior.md` — at n=58 instead of n=19, with peptide
position held fixed so the "central positions sit far from the anchors" confound
cannot operate.

## Result: the pre-registered hypothesis is NOT supported

The hypothesis was that the model places these residues where ordinary peptide
residues sit, largely ignoring the real conformation — i.e. apparent successes
are prior-matching. **The spread test refutes it directly.**

| position | crystal ψ: R (Mardia sd) | predicted ψ: R (Mardia sd) |
|---|---|---|
| P4 | 0.345 (83.6°) | **0.304 (88.4°)** |
| P6 | 0.448 (72.6°) | **0.495 (68.0°)** |

A model imposing a prior would produce a **narrow** predicted distribution. Stock
Boltz-1 reproduces the **full breadth** of the real conformational distribution at
both of the groove's freest positions — at P4 its predictions are if anything
slightly broader than reality.

**The pre-registered slope test, verdict AMBIGUOUS at both positions:**

| position | mean component slope | 95% CI | pre-registered verdict |
|---|---:|---|---|
| P4 | +0.411 | [+0.210, +0.603] | CI includes 0.5 → **ambiguous** |
| P6 | +0.537 | [+0.327, +0.720] | CI includes 0.5 → **ambiguous** |

The criterion fixed in advance was: survives only if the CI excludes 0.5,
falsified if it includes 1.0. Neither holds. **Per the pre-registration I cannot
claim it, and I am not going to.** Both CIs exclude zero, so there is real
conformational signal — the model captures roughly half the variation at the two
hardest positions. That is **partial shrinkage toward the mean, not prior
dominance.**

## And there is no systematic bias to blame either

Per-position signed error (predicted − crystal), 58 structures, bootstrap CIs.
Only three of fifteen tests clear zero, and all are small:

| angle | position | bias | 95% CI |
|---|---|---:|---|
| φ | 2 | −5.8° | [−8.6, −3.0] |
| φ | 7 | +6.0° | [+0.9, +11.3] |
| ψ | 6 | −12.9° | [−24.1, −1.8] |
| **ψ** | **4** | **+6.7°** | **[−6.4, +19.7]** — not distinguishable from zero |

So the model has no meaningful directional bias at P4.

## The consequence for everything this project has been doing

**7DYN's P4 ψ error is utterly typical.** Its error is **+31.2°**. The
distribution of per-structure |ψ error| at P4 across 58 ordinary structures has
**median 29.0°**, mean 52.1°, with 17/58 above 60°. 7DYN sits at roughly the
median.

> **A correction to my own analysis:** the script that produced this first
> compared 7DYN's single-structure error to the *confidence interval on the
> population mean* and concluded 7DYN was anomalous. That is wrong — a CI on a
> mean is narrow by construction (se = sd/√58) and is not the reference class for
> one structure. Against the correct reference, the per-structure error
> distribution, 7DYN is ordinary.

Combined with `RESULT_phosphosites_not_special.md` (phospho P4 conformations are
indistinguishable from ordinary P4 conformations, p = 0.75), this says:

- the P4 difficulty is **not phospho-specific**;
- it is **not 7DYN-specific** either;
- it is the general difficulty of the groove's conformationally free central
  positions, where **crystal ψ spans nearly the whole circle** (R = 0.345);
- and stock Boltz-1 already handles it better than the n=1 work implied.

## Per-position error, and why it must be read carefully

Mean Cα error after MHC superposition, 9-mers (n=58), beside crystal freedom:

| pos | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| mean err (Å) | 0.77 | 0.71 | 0.92 | 1.45 | 1.82 | **1.92** | 1.59 | 1.20 |
| crystal R_ψ | 0.96 | 0.98 | 0.95 | **0.345** | 0.88 | **0.448** | 0.93 | 0.97 |

**These absolute values are inflated and must not be quoted as accuracies.** MHC
fit rmsd across these structures ranges **0.77–4.54 Å** (median 1.03) and
correlates with P4 error at **r = +0.525**; the well-fitting half gives P4 1.210 Å
against 1.695 Å for the worse-fitting half. Part of the peptide error is global
misfit.

**The conclusions above are immune to this**, because φ and ψ are internal
coordinates: the spread test, the slope test and the bias test involve **no
superposition whatsoever**. Only this Cα table is affected, and it is reported
only for the *relative* ordering across positions.

The suggestive r(R_ψ, mean error) = **−0.559** across 8 positions — the freer a
position, the worse it is predicted — is **not claimed**: n=8, p ≈ 0.15, positions
are not independent, and freedom is confounded with distance from the anchor
residues. It needs the within-position design to be testable, which is what the
slope test above is.

## Not claimed

- One checkpoint (stock Boltz-1), one sampling configuration, 20 samples.
- 58 of 99 val99 records: 9-mers with complete peptide and MHC in both truth and
  samples. 24 were skipped; no analysis of what distinguishes them.
- val99 membership and any training-set overlap are not re-examined here.
- P5 has mean error 1.82 Å with R_ψ = 0.879 — high error *without* conformational
  freedom. Whatever is happening is not fully explained by freedom alone, and that
  is unresolved.
- Nothing here measures phosphate placement; it is backbone only.

## What this changes about Monday

The honest headline is now narrower and better supported: **the hard part of
pMHC-I peptide prediction is the conformationally free centre of the groove, and
it is hard for ordinary epitopes too — our phosphopeptide case was a window onto
a general problem, not a special one.** Stock Boltz-1 tracks about half the
variation there with no systematic bias. Claims that 7DYN's P4 shows something
unusual should not be made.
