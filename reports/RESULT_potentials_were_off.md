# Every phosphate result was measured with the bond constraints disabled

2026-12-12. A configuration finding, not an experiment. It caveats
`RESULT_typing_detaches_phosphate.md` and every chem-arm number we hold.

## The chain

1. **Upstream's default is steering ON.** `boltz-src/src/boltz/main.py:113,117`:
   `fk_steering: bool = True`, `guidance_update: bool = True`. `main.py:800-803`
   constructs `BoltzSteeringParams()` and disables both **only** when
   `--no_potentials` is passed.
2. **We pass `--no_potentials` on every chem-intervention run.**
   `scripts/ls6_chem_intervention.slurm` (line 228 before today's patch) had it
   hardcoded. So all four typing arms — `off`, `prune`, `treatment`, `sham` —
   ran with steering off, which is *not* what a Boltz-1 user gets by default.
3. **`rdkit_bounds_constraints` are consumed in exactly one place**:
   `boltz-src/src/boltz/model/potentials/potentials.py`. Nothing else reads
   them. They are the only carrier of explicit interatomic bound geometry at
   inference.
4. **Those constraints include the phosphoserine OG–P ester bound**, and the
   parent-typing patch goes to real trouble to keep them correct — the long
   comment at `data/parse/schema.py:~600` explains the index remap and warns
   that an unremapped constraint would "tie this phosphate to the following
   residue's backbone N."

**So the patch carefully preserves and remaps the one constraint that holds the
phosphate on, and then `--no_potentials` throws it away.** The 20/20 phosphate
detachment in the typed arms was measured with the only mechanism that could
have prevented it switched off.

This does **not** retract the detachment: `prune` keeps OG–P at 1.54 Å under the
*same* flag, so steering is not what distinguishes the arms, and the
identity-token contrast stands. What is open is whether the detachment is
*recoverable* — whether potentials pull the phosphate back on in the typed arms.

## Running

Jobs **3672142–3672145**: all four arms, `CHEM_SAMPLES=10`, with
`CHEM_POTENTIALS=on` (new knob, default off so existing numbers stay
reproducible). Readout is OG–P per arm. Three outcomes:

- **typed arms re-attach (OG–P → ~1.6 Å)** — the detachment is a flag artefact,
  `RESULT_typing_detaches_phosphate.md` needs a major caveat, and parent typing
  becomes viable again *provided* potentials are on.
- **typed arms stay detached** — the finding is robust and stronger, since it
  survives the constraint meant to prevent it.
- **everything changes** — then no chem-arm number transfers across the flag and
  the whole series needs rerunning before the 15th.

## The wider exposure — now TRACED, not speculation

**Our headline 0.728 Å / 0.744 Å val99 RMSD was also measured with steering
off.** The code path, end to end:

- `configs/mhc1_eval_basin_7dyn.yaml:402-408` sets `fk_steering: false` and
  `guidance_update: false`, and its own comment says the values "mirror
  `boltz predict --no_potentials`".
- `model/model.py:140` stores it; `model.py:350` passes `steering_args=self.
  steering_args` into `structure_module.sample()`, which is the call used
  whenever the module is not training — i.e. at validation.
- `model/modules/diffusion.py:467` and `:473` gate the fk-steering and
  guidance-update branches on exactly those two flags.

So the eval honours the block the same way `boltz predict` honours the flag.
Confirmed, not inferred.

**This is a defensible choice, and it was made deliberately** — the yaml comment
argues steering is an inference-time trick rather than part of the training
objective, so disabling it makes the metric "a clean measure of the model
itself", and notes that `num_particles: 3` would triple the diffusion batch on
top of `diffusion_samples`. Both points are sound.

**But it must be stated whenever the number is compared.** `GOAL.md` defines the
target against MHC-Fine's published median. Ours is "Boltz-1 with
inference-time steering disabled"; a Boltz-1 user running defaults gets steering
on, and MHC-Fine's figure comes from their own pipeline with whatever it
includes. **We do not know what default Boltz-1 scores on our split**, because we
have never measured it. Until we do, "0.728 Å" cannot be set beside 0.66 Å
without that qualifier.

The measurement is worth making and is the obvious follow-up, with one real
obstacle: `num_particles: 3` triples the diffusion batch, so a steering-on val99
may not fit in memory at the current `diffusion_samples`. Lower the samples
rather than the record count, so the split stays comparable.

## Why this went unnoticed

`scripts/ls6_chem_intervention.slurm:28` *documents* the flag — "steering is an
inference-time trick that is OFF in..." — so it was a deliberate choice, made
and recorded. What was never checked is **what the flag controls**. Knowing a
flag is set is not knowing what it disables.

## Not claimed

- No new structures measured yet; the jobs are in flight.
- I have not read `potentials.py` to confirm the OG–P bound is actually
  *enforced* rather than merely present among the constraints.
- I have not measured val99 with steering on; the exposure is traced, the
  consequence is not quantified.
