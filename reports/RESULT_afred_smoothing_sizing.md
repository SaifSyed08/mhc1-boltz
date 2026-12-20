# RESULT: AF3-ReD's default smoothing annihilates the bias on a peptide — but there is a window that works

Computed by `scripts/analysis/afred_smoothing_size.py` on our own crystal pairs, before
writing any port. Displacement fields are real: `d_i = x_i − y_i` between two experimental
structures of the same system, which is the motion a repulsive bias would have to drive.

AF3-ReD applies `F̃_i = −(1/N_i) Σ_{|j−i| ≤ n_smooth} ∇_j V` with **n_smooth = 10 Cα**
(Ohnuki & Okazaki, *JACS Au* 2026, [doi 10.1021/jacsau.6c00596](https://doi.org/10.1021/jacsau.6c00596)),
because "the denoising process lacks constraints between adjacent atoms, such as covalent
bonds." Their targets are 300–900 residues. Ours are 9–12.

## Regime B — collective variable over the peptide only: the force is exactly zero

Kabsch superposition is optimal, so `Σ_i (x_i − y_i) = 0` identically (measured residual
~1e-15 Å). A uniform window that spans the whole chain therefore averages the force to
**zero**, not to something small.

Fraction of repulsive force surviving, `‖F̃‖ / ‖F‖`:

| n_smooth | 7CIQ→7CIR | 7CIQ→7DYN | 4NNY→4NNX | 3FQT→3FQU |
|---:|---:|---:|---:|---:|
| 0 | 1.000 | 1.000 | 1.000 | 1.000 |
| 1 | 0.584 | 0.586 | 0.675 | 0.487 |
| 2 | 0.439 | 0.390 | 0.439 | 0.293 |
| 3 | 0.327 | 0.259 | 0.284 | 0.205 |
| 4 | 0.256 | 0.200 | 0.216 | 0.154 |
| 6 | 0.123 | 0.112 | 0.088 | 0.071 |
| 8 | 0.027 | 0.021 | **0.000** | **0.000** |
| **10 (default)** | **0.000** | **0.000** | **0.000** | **0.000** |

This is not a degradation, it is annihilation. Ported as published, with a peptide-only
CV, AF3-ReD would apply no bias at all and would look exactly like unbiased Boltz.

## Regime A — collective variable over the whole complex: the peptide is *not* swamped

I expected the peptide to be drowned out at 2.4–2.6% of the Cα. It is not, and this is the
most encouraging number in the analysis:

| pair | peptide Cα share | peptide share of squared displacement |
|---|---:|---:|
| 7CIQ→7CIR | 2.59% | **26.4%** |
| 7CIQ→7DYN | 2.60% | **39.2%** |
| 4NNY→4NNX | 2.36% | **61.4%** |
| 3FQT→3FQU | 2.36% | **56.1%** |

A 10- to 26-fold enrichment, because these are matched pairs of the same allele: the MHC
genuinely does not move, so almost all the displacement an RMSD-based bias could see is
peptide. A complex-wide collective variable is therefore effectively peptide-targeted on
our system without any special casing. That is a property of matched pairs and would not
hold for a method applied across alleles.

Regime A also escapes the zero collapse, because the peptide sub-block is no longer
zero-mean (mean displacement 0.37–0.89 Å). But the default window still spans the peptide,
and what survives is only the uniform part:

| pair | kept (rigid translation) | discarded (deformation) |
|---|---:|---:|
| 7CIQ→7CIR | 19.9% | 80.1% |
| 7CIQ→7DYN | 11.6% | 88.4% |
| 4NNY→4NNX | 28.7% | 71.3% |
| 3FQT→3FQU | 24.9% | 75.1% |

The deformation is the state change. Keeping the translation and throwing away the
deformation is the wrong 20%.

## Verdict: viable, with one measured deviation from the paper

**Collective variable over the whole complex, n_smooth = 2.** That combination keeps the
peptide dominant (26–61% of the signal from 2.5% of the atoms), avoids the Kabsch-zero
collapse entirely, and retains 29–44% of the repulsive force instead of 0%.

The honest caveat: the authors introduced smoothing because unsmoothed forces "are not
effective at facilitating concerted motions," and n_smooth = 2 is much closer to
unsmoothed than to their default. Whether ±2 residues is enough concertedness on a 9-mer is
an empirical question their paper cannot answer, because they never tested a chain this
short. It is cheap to answer directly — their own cost figures are 12m24s vs 12m13s for 100
structures — and the covalent gate we already run would detect the failure mode they
describe but never quantified.

**What this does not establish.** This is a kinematic calculation on crystal displacement
fields, not a sampling experiment. It shows what the smoothing kernel does to a force of
the right shape; it does not show that a bias of that shape moves Boltz into the second
basin. It rules a configuration out and narrows the rest — nothing more.
