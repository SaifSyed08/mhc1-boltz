# Where the projection does its work: by sigma, by atom class, normalised
Job 3678089 (2 records, 5 samples, w = 0 / 2 / 4, whole-residue projection, trace only).

**Answer: the correction is concentrated early in MAGNITUDE and late in INFLUENCE. 82-86% of the
total correction in Angstroms falls above sigma 3 -- but that is equally true of the UNGUIDED arm,
so it is a property of the noise schedule, not of guidance. Measured against the model's own
denoising step, the projection is negligible at high sigma (1-4% of the step) and dominant near
convergence (55% of the step at w=2, 94% at w=4, peptide backbone). Delaying guidance would
therefore not help; tapering it OFF as sigma falls is what this supports.**

## Correction as a fraction of the model's own denoising step (peptide backbone)
| sigma band | denoise step (A/atom) | w=0 | w=2 | w=4 |
|---|---|---|---|---|
| 10-30 | 20.7 | 0.01 | 0.02 | 0.04 |
| 3-10 | 8.1 | 0.02 | 0.03 | 0.07 |
| 1-3 | 3.2 | 0.03 | 0.05 | 0.11 |
| 0.3-1 | 1.1 | 0.03 | 0.10 | 0.18 |
| 0.1-0.3 | 0.34 | 0.07 | 0.27 | 0.48 |
| 0-0.1 | 0.06 | 0.17 | **0.55** | **0.94** |
Near convergence at w=4 the projection moves backbone atoms almost as far as the model does. At
that point the projection, not the network, is choosing the final geometry. Part of this is the
step shrinking, but the /w0 ratios below control for that and still rise as sigma falls.

## Guidance-induced excess, relative to the unguided arm in the same band (ratio of corrections)
| sigma band | backbone w=2 | backbone w=4 | side chain w=2 | side chain w=4 | phosphate w=2 | phosphate w=4 |
|---|---|---|---|---|---|---|
| 10-30 | 1.5 | 3.5 | 1.2 | 3.3 | 1.1 | 1.3 |
| 3-10 | 2.0 | 4.5 | 1.1 | 3.0 | 1.1 | 1.2 |
| 1-3 | 1.8 | 4.0 | 0.9 | 2.2 | 1.1 | 1.3 |
| 0.3-1 | 2.9 | 5.6 | 1.7 | 3.9 | 1.6 | 3.3 |
| 0.1-0.3 | **3.8** | **6.8** | 2.9 | 6.4 | 1.5 | 2.6 |
| 0-0.1 | 3.3 | 5.6 | 2.7 | 5.0 | 1.3 | 2.0 |
The damage guidance adds does NOT decay as the trajectory converges: in relative terms it peaks at
sigma 0.1-0.3. So it is not a transient of the high-noise regime that later steps clean up.

## Totals over the trajectory, by atom class (sum of mean per-atom correction over traced steps)
| class | w=0 | w=2 | w=4 | w=4 / w=0 | share above sigma 3 (w=2) |
|---|---|---|---|---|---|
| phosphate | 111.6 | 120.9 | 147.1 | 1.3x | 85% |
| peptide side chain | 26.6 | 30.9 | 84.4 | 3.2x | 85% |
| peptide backbone | 20.9 | 39.2 | 86.3 | **4.1x** | 72% |
| receptor | 0.20 | 0.20 | 0.23 | 1.1x | 54% |
* **The phosphate carries the largest absolute correction at every strength and is the LEAST
  amplified by guidance (1.1-1.3x).** Its geometry is hard for the model regardless -- 112 A of
  cumulative correction at w=0, with no guidance at all.
* **The backbone is the most amplified (4.1x at w=4)** and is where guidance does its damage.
* The receptor is essentially untouched (0.20 A cumulative, 0.001 A per step). Its C(i)-N(i+1)
  bonds ARE projected -- the cn class covers all 379-383 of the structure's peptide bonds, not
  just the peptide's -- so this is evidence that guidance is not wrecking the receptor backbone.
  It is NOT a clean bill of health for the receptor's angles or side chains, which no class covers.
* Guidance-induced excess, peptide atoms only: 34.5 A total at w=2 (63% above sigma 3, 25% below
  sigma 1), 159.5 A at w=4 (78% / 15%).

## What this implies for a schedule
* **Delaying guidance to high sigma is already known not to work**: the sigma >= 30 window arm kept
  the chemistry and lost the whole gain (RESULT_contrast_amplification...md). This trace says why
  that was a bad place to look -- high sigma is where the projection's corrections are large in
  Angstroms but trivial against the step, i.e. where guidance is cheapest, not where it earns the
  gain.
* **The testable schedule is the opposite one: full w in the 3-30 band, tapering to 0 below about
  sigma 1.** Below 1 the projection is overriding half to all of the model's step, which is where
  the strained chi1 rotamer and the residual N-CA compression most plausibly come from -- and only
  5% (w=2) of the guidance-induced excess lives below sigma 0.1, so little should be lost.
* A taper is one new parameter, so it must be pre-registered against the same five criteria and
  must not be tuned on these two records.

## Limits
2 records, 5 samples, one seed; the trace reports per-step mean and max per class, so within-band
distributions are not available. Sigma and the pre-denoising coordinates are read from the
sampler's frame; the run asserts zero unreadable rows (702 traced steps, 0 with sigma unread).
