# Plan: bias Boltz's own sampling toward the P6 clash-clearance signal, instead of post-selecting after the fact

2026-12-22. Design only -- nothing in this document has been run. Written for review
before any GPU time is spent, per Saif's explicit ask to scope the "shift sampling
toward the correct cluster" idea.

## Why this, and why now

`RESULT_oracle_free_cluster_plus_clash.md` already gets real mileage from the P6
clash-clearance signal, but only AFTER the fact: generate 200 samples, cluster, throw
away the ~47% that land in the worse cluster. That is free (no new compute), but it
caps the ceiling at whatever fraction of unguided samples happen to land well. The
question here is whether the SAME signal, used DURING sampling instead of after it,
can raise that fraction -- more good samples per unit of GPU time, not just better
post-hoc picking from a fixed batch.

`RESULT_bondcheck_and_p4_clash_generalization.md` (today, same session) gives this plan
a built-in negative control for free: we now know the clash-clearance signal works at
P6, is null at 7CIR's own P4, and is actively backwards at 7DYN's and 4NNX's own P4.
Running the SAME guidance mechanism at both P6 (expect: helps) and P4 (expect: does
nothing or hurts) on the SAME record is a real specificity check, not an extra arm added
for padding -- if guidance "finds improvement" at P4 too, that says the guidance
pathway is non-specific/broken, independent of whether P6 looks good.

## Mechanism: classifier-style guidance on a differentiable clash scalar

This project already has a working guidance injection point: `patches/contrast_guidance_patch.py`
adds a term to `AtomDiffusion.sample()`, right after the denoiser is called each step,
of the form `D_B + w * (D_B - D_A)` (amplifying the difference between a phosphorylated
record's denoiser output and its unmodified partner's, on shared atoms). **This plan
reuses the same injection point but a structurally different mechanism** -- not a
paired-record contrast, a single-trajectory classifier-guidance gradient:

1. At each denoising step, after computing the denoised prediction `D(x_t)`, compute
   the clash-clearance scalar `C(D(x_t))` at the known phosphosite (same definition as
   `combined_cluster_clash.py`: min distance from the phosphate's P/O1P/O2P/O3P atoms
   to every other resolved atom).
2. `min()` has a gradient that is zero almost everywhere and discontinuous at the
   argmin -- useless for gradient ascent. Replace it with a **soft-min** (negative
   LogSumExp of `-distances / tau`, `tau` a temperature, e.g. 0.5-1.0 A) for the
   guidance term only; keep the real `min()` for all scoring/evaluation, so the
   smoothing is confined to the guidance signal and never touches a reported number.
3. Add `w * grad_x C_soft(D(x_t))` to the prediction before the next step, same
   additive-at-the-output pattern `contrast_guidance.py` already uses (no need to
   backprop through the denoiser network itself -- treat `C_soft` as a function of the
   OUTPUT coordinates only, autograd through that alone).
4. `w` is the one knob the pilot sweeps.

## Known risks, all already paid for by this project's own ledger -- not a blank slate

- **Guidance amplifies whatever direction a trajectory already has; it does not reliably
  create a new one** (`RESULT_guidance_is_an_amplifier.md`). A trajectory already headed
  toward low clearance may not flip baskets just because it's pushed a little; the same
  report found guidance amplifies ALREADY-wrong-signed controls further wrong. Direct
  implication here: don't be surprised if the win is smaller than the post-hoc selection
  gap (0.751 vs 1.194), and watch for the guided pool's WORST samples getting worse, not
  just its mean getting better.
- **Must run under keyed noise, and must not run under fk_steering** -- `contrast_guidance_patch.py`
  already refuses both for documented reasons (unmatched noise turns a guidance
  comparison into a noise-draw comparison; fk_steering permutes trajectory rows
  mid-run). This plan's w-sweep inherits both refusals.
- **The paired-comparison hazard from `run-hygiene-rules` principle 7**: `AtomDiffusion.forward`
  draws its own sigma and noise, and `center_random_augmentation` its own rotation. The
  w=0 vs w>0 comparison in this pilot is a paired comparison and MUST hold the noise/
  rotation draw fixed across w values (vary only the guidance code path), or the
  comparison partly measures different noise draws, not different guidance strength.
  Concretely: seed the keyed-noise generator identically across every w in the sweep,
  and assert this before trusting any result (compare x_T, the INITIAL noise, across
  arms, not just the final samples).
- **Soft-min temperature is a real nuisance parameter**, not a detail: too sharp and the
  gradient is as useless as the hard min; too soft and the guidance pushes on atoms that
  aren't actually the clash-determining ones. Sweep `tau` on the pilot's smallest arm
  before committing to one value for the full sweep.

## Pilot design (pre-registered, before any job runs)

- **Record**: 7DYN only, at P6 (the position we know works) -- NOT a full multi-record
  run yet.
- **Negative control, same record, same pilot**: the identical guidance code, `w` and
  `tau` unchanged, pointed at 7DYN's own P4 instead of P6. Expectation, stated BEFORE
  running: no improvement, possibly worse, consistent with
  `RESULT_bondcheck_and_p4_clash_generalization.md`'s finding that P4's clearance signal
  is backwards there. If P4 guidance "helps" by a similar margin to P6, treat that as
  evidence the mechanism is non-specific before trusting the P6 result.
- **Sweep**: w in {0, 1, 2, 4}, n=20 samples per arm (matches this project's established
  pilot-size convention elsewhere, e.g. the n=20/n=20 contrast-guidance work).
- **Success criterion, fixed now, not after seeing results**: the guided pool (w>0, P6)
  must show BOTH (a) higher mean clash-clearance than the w=0 pool, driven by a real
  distributional shift (report the full distribution, not just the mean -- a shift
  carried by 2-3 outliers fails this), AND (b) lower mean rmsd-to-truth than the w=0
  pool. Clearance improving without rmsd improving would mean the guidance is pushing
  the right knob without it mattering -- report that honestly as a partial/null result,
  not as success.
- **What this pilot does NOT attempt**: no claim about which w is "best" (that needs a
  real sweep over more values and seeds, not a 4-point pilot), and no claim this
  generalizes to other families until it's shown to work on 7DYN at all.

## Cost

Rough estimate only, not yet measured for this specific job: existing basin-block
generation (200 samples, no guidance) ran its diffusion rollout in minutes per batch on
an A100 (per `run-hygiene-rules` memory, a 200-sample diffusion rollout completed in
~16 minutes before the confidence stage). This pilot is 4 w-values x 2 positions
(P6 + P4 control) x 20 samples = 160 samples total, plus the guidance gradient adds
some per-step overhead (one extra forward-mode gradient per denoising step) that hasn't
been measured yet. Ballpark: under an hour of A100 time for the whole pilot, but this
should be confirmed by timing the FIRST arm (w=1, P6, n=20) before launching the rest,
not assumed.

## Addendum, before writing any code: guidance in THIS codebase already has a documented, severe side effect on validity

Found while reading the existing patches to compose with, not assumed: contrast guidance
(the only other additive per-step guidance ever run here) **broke backbone geometry badly
as a side effect**, worse than the bond-length gate alone can see.
`RESULT_contrast_amplification_moves_the_peptide_and_breaks_the_bonds.md`: chemically
intact samples fell from 36% (w=0) to 6% (w=4). `bond_projection.py` was built
specifically to fix this and was applied -- and
`RESULT_bond_projection_fixes_the_gate_not_the_backbone.md` found it fixes the bonds it
directly projects (C-N, optionally N-CA/CA-C) but an INDEPENDENT post-hoc check
(`check_backbone_geometry.py`, calibrated to 0 flags on the crystals) still showed omega
distortion at 56-58% and CA-CA spacing out of band at 87-88% with guidance on, versus 2%
and 34% unguided -- WORSE than baseline, projection notwithstanding. This is the exact
same injection pattern (an additive nudge to `atom_coords_denoised` every step) my clash
guidance would use, so there is no reason to expect it is immune.

**Two changes to the plan because of this, decided before any code is written:**
1. **Compose with `bond_projection.py`, don't reinvent it.** Its own docstring already
   says it acts "after guidance and before the update" -- apply clash guidance first each
   step (nudge toward higher clearance), then bond projection (clean up whatever that
   nudge does to C-N/N-CA/CA-C), matching the order the project already built for exactly
   this situation.
2. **The success criterion now REQUIRES `check_backbone_geometry.py`'s independent
   flags (omega, angles, CA-CA, clashes) at parity with or better than the unguided pool
   -- not just higher clearance and lower rmsd.** Bond-length validity alone is not
   enough evidence, because this project already watched bond-length validity pass while
   the backbone was still wrong. This check is independent of what bond projection pins
   by construction, so it isn't circular the way the gate alone would be.
3. **Shrink the w-sweep.** Contrast guidance was already clearly damaging at w=2 (its own
   `w` scale, a different signal than clash guidance's gradient, not directly comparable
   in magnitude, but a real cautionary upper bound). First pilot: w in {0, 0.1, 0.3, 1.0},
   not {0,1,2,4} -- find where damage starts before pushing past it.

## What's needed before this can run

1. The actual patch to `boltz-src`'s `diffusion.py` (the guidance-injection code sketched
   above) -- not written yet. Should be built and unit-tested the same way
   `src/contrast_guidance.py` was (pure-array code, numpy/torch dual-mode, tested with
   mutants per the project's "mutation-test the check" rule) before touching the real
   sampler.
2. Explicit go-ahead on GPU time, even for the pilot -- holding here per the standing
   rule that nothing gets spent without confirming first.
