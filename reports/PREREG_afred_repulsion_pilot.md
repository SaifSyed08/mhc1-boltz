# PRE-REGISTRATION: AF3-ReD repulsive guidance on 7CIR

Written **before any repulsion job runs**. Anything not written here is post hoc and must be
labelled so. Implementation: `src/afred_repulsion.py` (commit `fa05a07`), wired into
`boltz-src/.../diffusion.py` as an extra potential on the `guidance_update` channel.

## Why this and not ConforMix

ConforMix's distinctive component is particle resampling, which permutes trajectory rows and
is refused outright under `BOLTZ_KEYED_NOISE`. AF3-ReD gets the same effect — mass pushed off
the dominant basin — through a per-sample additive gradient with no cross-sample coupling,
so it is keyed-noise safe. See `reports/MEMO_apegen2_and_af3red_read.md`.

## Dependency, stated plainly

The repulsion rides `guidance_update`, so it cannot run with potentials off. **The matched
baseline is therefore job 3696434** (`PREREG_steering_pilot_potentials_were_off.md`), not the
original potentials-off basin run. If 3696434 shows the guidance channel does nothing on our
path, this pilot has no route in and does not run.

## Reference set

7CIR's own 200 basin samples — four seed blocks of 50 (`BOLTZ_SEED` 20261216–19), all
coordinates retained. **161 of 200 pass the r_cut = 0.5 Å membership filter**, against the
169/200 that sat nearer 7DYN than 7CIR in the basin result. The filter is selecting the
collapsed basin, which is its purpose: repelling from *every* sample would push mass out of
the target basin too. 7DYN likewise uses its own 200.

## Stage 1 — EXPLORATORY, one seed block, not reported as evidence

Seed 20261216 only, 50 samples, scope `groove`, n_smooth 2.

| arm | weight | sigma |
|---|---:|---:|
| R-a | 0.05 | 1.0 |
| R-b | 0.05 | 2.0 |
| R-c | 0.20 | 1.0 |
| R-d | 0.20 | 2.0 |

AF3-ReD reports no numerical weight; σ = 1 Å and 2 Å are the values they test. 0.05–0.20
brackets Boltz's own potential weights (0.05 for PoseBusters/Stereo/Planar, 0.15
Connections, 0.5 symmetric-COM).

**Purpose: pick one setting. Nothing from stage 1 enters a claim.** Selection rule, fixed
now: the arm with the highest B0-gated B1 rate; ties broken by lower mean peptide RMSD to
7CIR; if no arm exceeds the baseline's B1, **the pilot reports a null and stage 2 does not
run**.

## Stage 0 — the sanity arm, which must return exactly nothing

`BOLTZ_RED_SCOPE=peptide`, `n_smooth=10`, any weight. The measured gradient there is
8.5e-15 (`RESULT_afred_smoothing_sizing.md`), i.e. zero: Kabsch optimality forces
`Σ d_i = 0`, so a window spanning the chain averages it away. Under keyed noise with a fixed
seed the sampler is deterministic, so this arm must come out **bit-identical** to job
3696434's output for the same record and seed.

This is the most important arm in the pilot and it is not a formality. **Ported at the
published settings with a peptide-scoped CV, AF3-ReD applies no bias at all** — and the
resulting clean null would read as "repulsive guidance does not help peptide-MHC", which is
exactly the kind of negative result that gets believed. Any deviation from bit-identity means
the wiring is wrong and everything downstream is void.

## Stage 2 — CONFIRMATORY, pre-specified before stage 1 is inspected

One setting, chosen by the stage-1 rule, run on all four seed blocks (200 samples) for 7CIR
and 7DYN. Reported against job 3696434 on the basin run's own criteria, unchanged:

1. **Physically valid recovery** — B0 covalent-gate rate. Potentials-off baseline 51/200 =
   0.255; the potentials-on value from 3696434 replaces it as the comparator.
2. **State-specific recovery** — B1 `rmsd(7CIR) < rmsd(7DYN)`, B2 `rmsd(7CIR) ≤ 1.10 Å`,
   B3 both, raw and B0-gated, Jeffreys 95%. Potentials-off baselines 31/200 = 0.155,
   2/200 = 0.010, 2/200 = 0.010.
3. **Absolute structural accuracy** — min and mean peptide Cα RMSD to each record's own
   crystal, and the best-of-N curve for N = 1…200, resampled without replacement, 10,000
   resamples, 5th–95th bands. Potentials-off best-of-200 = 0.824 Å backbone.

Seed-block variation is reported as **sampling uncertainty**, separately from anything said
about families.

## Predictions, so this can fail

- **7CIR B1 rises, 7DYN accuracy falls.** 7DYN's samples are already mostly right
  (123/200 at the B2-equivalent), so repelling it from its own basin must hurt. That
  asymmetry is the signature of genuine basin escape. **If both records improve, the effect
  is generic diversity, not basin escape, and the interpretation changes.**
- **B0 falls.** AF3-ReD's named failure at large weight is steric clashing, and their paper
  reports no stereochemistry metric at all. Our covalent gate measures what theirs did not.
  A validity cost is expected; the question is the exchange rate against B1.
- **Best-of-200 to 7CIR improves more than mean RMSD does.** The bias widens the ensemble;
  it does not make the typical sample better.

## Costs that are real

- **Tuning σ and w on 7CIR spends its held-out status for generalisation.** 7CIR is one of
  only five post-cutoff records — the only ones genuinely unseen by the pretrained model
  (`AUDIT_exposure_and_dataset_expansion.md`). After this pilot, any claim that repulsion
  generalises must be tested on a record not used here: 7RZD/7RZJ or 7S8A/7S8F. This is
  accepted deliberately, and recorded so it cannot be forgotten later.
- **`n_families = 1`.** 7CIR and 7DYN are both RRFSRSPIRR. Nothing here can speak to
  families.
- The rotation derivative is dropped in the groove scope, where align ≠ score and the
  envelope argument does not hold. It is an approximation for a term whose only job is to
  point away from a basin, and it is named in the code.
