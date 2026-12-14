> **SUSPENDED 2026-12-14, before running.** The oracle interpolation shows the guidance step is
> orthogonal to the correction 7ciq/7cir needs (cos 0.005 to -0.169 on the ensemble mean), so no
> scalar schedule -- taper included -- can recover more than ~3% of its error. Tuning a schedule
> would be fitting a parameter against a defect it cannot reach.
> See RESULT_oracle_interpolation_and_rigid_split.md.

# Pre-registration: tapering guidance off at low sigma

Written 2026-12-14, BEFORE the two-seed replication (job 3678154) reported and before any taper
arm existed, so the design cannot be shaped by either result. Runs only after replication.

## What the trace established (RESULT_projection_trace_by_sigma.md)
Against the model's own denoising step, the projection's correction to peptide backbone atoms is
1-4% at sigma 10-30 and 55% (w=2) to 94% (w=4) below sigma 0.1. The guidance-induced excess does
not decay as the trajectory converges -- relative to unguided it PEAKS at sigma 0.1-0.3 (3.8x at
w=2). Meanwhile only 5% of that excess, in Angstroms, lives below sigma 0.1. So the low-sigma
region is where guidance is most disruptive per unit of work it does, and where removing it costs
least. The already-run sigma >= 30 window arm (no gain, clean chemistry) rules out the opposite
schedule.

## The change: one parameter
A multiplier on w that is 1 above `sigma_hi` and 0 below `sigma_lo`, linear in log sigma between:

    w_eff(sigma) = w * clip( log(sigma/sigma_lo) / log(sigma_hi/sigma_lo), 0, 1 )

with **sigma_lo = 0.3, sigma_hi = 3.0** -- chosen from the trace bands BEFORE any taper arm ran,
not fitted: 3.0 is where corr/step starts climbing (0.05 -> 0.10 -> 0.27 -> 0.55) and 0.3 is the
bottom of the band where the guidance-induced excess peaks. No other value will be tried unless a
run fails for a stated reason, and if one is, the change will be reported as a second experiment,
not folded into the first.

## Arms (5 records, 50 samples, seed 20261208, resid projection, sigma_max 30 as before)
* `tap2`  w=2 with the taper
* `tap4`  w=4 with the taper
References already on disk: bp_r0, bp_r2, bp_r4, ref5_w0.

## Criteria -- the SAME five as the whole-residue pilot, plus the one it failed
A taper is proposed to fix the torsion failure, so that criterion is primary here:
1. **TORSIONS (primary).** chi1 staggered-well occupancy at the modified residue >= 54%, the
   unguided value that bp_r2 missed at 40%; chi1 circular spread >= 0.8x unguided.
2. **GAIN RETAINED.** Ungated projection >= 0.285 A (7ciq/7cir) and >= 0.261 A (7ciq/7dyn), the
   same bars every arm has been held to. bp_r2 scored 0.337 / 0.378, so the taper may lose up to
   15% and 25% of its gain respectively and still pass; losing more than that means the low-sigma
   guidance was carrying the recovery and the taper is the wrong trade.
3. **ACCURACY.** per-state pepCA RMSD within +0.30 A of unguided on every B record.
4. **SPECIFICITY.** |dpred| responsive/control >= 2.0.
5. **CLASHES.** within +5 points of unguided.
Band-based chemistry checks are reported and prove nothing (they pass by construction).

## What each outcome means, written now
* **Torsions fixed and gain retained** -> the low-sigma guidance was pure damage; the taper becomes
  the default and the replication is repeated with it.
* **Torsions fixed and gain lost** -> the recovery was being produced by the same low-sigma
  guidance that strains the rotamer. That is a real finding about the mechanism, not a failure of
  the implementation, and it would say the contrast signal and the chemical damage are not
  separable by scheduling.
* **Torsions not fixed** -> the strained rotamer is not caused by low-sigma guidance, and the
  explanation must be sought elsewhere (candidates: the projection's own action on CB/OG at low
  sigma, or guidance at 3-30 propagating into a torsion that later steps keep).

## Implementation note
The taper belongs in src/contrast_guidance.py as a function of sigma applied to w, with a unit test
asserting (a) w_eff == w above sigma_hi, (b) w_eff == 0 below sigma_lo, (c) monotonicity, and
(d) that setting sigma_lo == sigma_hi == 0 reproduces the untapered path BIT-IDENTICALLY, so the
existing arms stay reproducible.
