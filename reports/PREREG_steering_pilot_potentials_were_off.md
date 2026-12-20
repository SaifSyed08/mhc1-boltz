# PRE-REGISTRATION: Boltz-1's own physical potentials, which we have never had on

Written **before the job runs**. Any analysis choice not written here is post hoc and must
be labelled so in the result.

## The finding that forced this

Every evaluation in this project has run with `guidance_update: false` **and**
`fk_steering: false`. That block appears in all 40+ eval configs with the comment

> Values mirror `boltz predict --no_potentials`. Steering is an inference-time trick, not
> part of the training objective, so leaving it off is what makes the validation metric a
> clean measure of the model itself.

The reasoning is sound for a training metric and the choice was deliberate. The consequence
was not carried forward: **every physical-validity number we have reported is a
`--no_potentials` number**, measured with `VDWOverlapPotential`, `PoseBustersPotential`,
`ConnectionsPotential`, `ChiralAtomPotential`, `StereoBondPotential` and
`PlanarBondPotential` all disabled. That includes the 7CIR steric clash behind correction
C2, and the B0 covalent-gate rate of **51/200 = 0.255** in the basin run. Nobody runs Boltz
this way in practice.

So before any ConforMix-style intervention is scored on "physically valid recovery", the
baseline has to be Boltz-1 as shipped, not Boltz-1 with its validity machinery switched off.

## Compatibility with keyed noise: resolved in the source, not assumed

`src/boltz/model/modules/diffusion.py` splits steering into two mechanisms that behave
completely differently under `BOLTZ_KEYED_NOISE`:

- **`guidance_update`** (lines 915–945) accumulates an analytic energy gradient and does
  `atom_coords_denoised += guidance_update`, per sample, with no cross-sample coupling and
  no network forward. **Compatible.** Sample *i* of one run still corresponds to sample
  *i* of its pair.
- **`fk_steering`** (lines 947–981) does `atom_coords = atom_coords[resample_indices]`.
  Row permutation mid-trajectory. The sampler **refuses** this with keyed noise (line 647),
  and the refusal is correct, not an arbitrary guard: resampling destroys the pairing the
  keyed-noise patch exists to create.

This settles the ConforMix question in advance. ConforMix is classifier guidance **plus**
particle resampling **plus** filtering. Its guidance half maps onto `guidance_update` and a
custom potential, and runs keyed. Its resampling half maps onto `fk_steering` and **cannot**
run keyed. A ConforMix pilot is therefore either (a) guidance-only and paired, or
(b) complete and unpaired — and that is a real design fork, not a configuration detail.

## Arm

Identical to the basin run in every respect except one asserted line.

| | basin baseline (job 3684691) | this pilot |
|---|---|---|
| checkpoint | `zeroshot_4nny-4nnx_s20261214` | same |
| records | `7cir`, `7dyn` | same |
| samples | 200 | same |
| `BOLTZ_KEYED_NOISE` / `BOLTZ_SEED` | 1 / 20261208 | same |
| `fk_steering` | false | **false** (must stay: refused with keyed noise) |
| `guidance_update` | false | **true** |
| `num_gd_steps` | 16 | same |

Config `configs/mhc1_eval_cirdyn_s200_guid.yaml`, created by a script that asserted the
diff is **exactly one line**, `guidance_update: false` → `true`, with the 200-sample and
training-sample anchors re-checked afterwards. Baseline wall time was 19m36s on 3×A100, so
this is a ~30-minute job, not a budget item.

## The three metrics, fixed now

Scored by the same scorers and the same groove frame as the basin run, against the same
criteria, so the comparison is a difference and not a re-definition.

1. **Physically valid recovery** — B0 covalent-gate pass rate. Baseline **51/200 = 0.255**.
   Jeffreys 95% interval on the difference of proportions.
2. **State-specific recovery** — B1 assignment `rmsd(7CIR) < rmsd(7DYN)`, B2
   `rmsd(7CIR) ≤ 1.10 Å`, B3 both, each raw and B0-gated. Baselines **31/200 = 0.155**,
   **2/200 = 0.010**, **2/200 = 0.010**. 7DYN control baseline **123/200 = 0.615**.
3. **Absolute structural accuracy** — min and mean peptide Cα RMSD to each record's own
   crystal, plus the best-of-N curve for N = 1…200 by resampling without replacement,
   10,000 resamples, 5th–95th bands. Baseline best-of-200 = **0.824 Å** (backbone; the
   best fully valid sample is worse, per the 2026-12-17 amendment).

## Predictions, so the result can be wrong

- **Metric 1 rises.** The potentials exist to fix exactly the geometry the covalent gate
  measures. If B0 does not move, the potentials are not reaching the modified residue and
  that is itself the finding.
- **Metric 2 does not rise.** In the basin run the B1 rate was **0.157 among intact samples
  and 0.154 among broken ones** — state assignment and chemistry are uncorrelated there.
  Physical guidance has no term that knows about phosphorylation state, so it should move
  validity without moving selection. If B1 *does* rise materially, the "broken chemistry is
  irrelevant to selection" reading is wrong and needs retracting.
- **Metric 3 may worsen slightly.** Guidance pulls toward a geometry prior, not toward this
  crystal; best-of-200 is a minimum over draws and guidance narrows draws.

## What this pilot cannot license

- It is **one family** (RRFSRSPIRR) and **two records**. A validity gain here is a fact
  about 7CIR/7DYN under these weights, not about pMHC.
- It does **not** test ConforMix. It establishes the baseline ConforMix would have to beat,
  and it tells us whether the guidance channel does anything at all on our system before we
  write a custom potential into it.
- A validity gain does **not** retroactively repair published validity numbers; it means
  those numbers were measured in the `--no_potentials` configuration and must be labelled
  that way wherever they appear.
