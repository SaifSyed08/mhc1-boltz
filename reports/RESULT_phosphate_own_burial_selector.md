# Phosphate-own-burial confirms the responsive-site hypothesis cleanly, but is not a cross-family selector

2026-12-21. Executes `PREREG_phosphate_own_burial_selector.md`. All four tests computed and
reported together, as pre-registered — no sequential reveal.

## The result

| test | n | rho | Holm p | verdict |
|---|---:|---:|---:|---|
| 7CIR-cond, P4 (predicted null) | 200 | +0.084 | 0.95 | null, as predicted |
| 7DYN-cond, P4 (predicted null) | 200 | +0.064 | 1.00 | null, as predicted |
| **7DYN-cond, P6 (predicted real)** | 200 | **-0.401** | **2.0e-8** | **survives, as predicted** |
| 4NNX-cond (RQASLSISV, n=50) | 50 | -0.065 | 1.00 | null |
| 3FQU-cond (GLLGSPVRA, n=50) | 50 | +0.002 | 1.00 | null |

## The control held, which is what makes the P6 result trustworthy

Both predicted-null tests (P4, the buried/backbone-invariant site, in both conditioning
arms) land exactly where predicted: no correlation. **The positive result sits only at the
one site an independent, pre-existing, a priori hypothesis — `RESULT_the_benchmark.md`'s
cross-complex observation that 7DYN's P6 is the exposed, state-responsive phosphosite —
predicted it would.** This is not a generic "SASA looks weird in bad samples" artifact: the
exact same samples' P4 burial shows nothing. That specificity is the finding.

Crystal-truth burial values, for context: 7CIR P4 = 0.182, 7DYN P4 = 0.542, 7DYN P6 = 0.000.
Note P4's own burial actually **differs** between the two crystals (0.18 vs 0.54) even
though P4's *backbone position* is near-invariant — burial and position are different
observables, exactly the distinction `TRAPS.md` already warns never to conflate.

## It does not generalize across families — stated plainly, per the instruction

4NNX and 3FQU each show essentially zero correlation (rho within 0.07 of zero), not just
non-significant — these are not borderline misses at low power, they look like a genuine
absence of the relationship in these families. 3FQU's own modified residue is itself quite
exposed in the crystal (burial 0.029, comparable to 7DYN P6's 0.000), so "the site is
exposed" alone is not sufficient for the signal to appear — whatever makes 7DYN's P6
responsive is not reducible to exposure level alone.

**Honest conclusion, matching the standard set for this investigation**: this is a real,
well-controlled, single-family confirmation of the solvent-exposure/state-sensitivity
hypothesis at the within-ensemble level (new; `RESULT_the_benchmark.md` only tested it
cross-complex with one measurement per complex and a crude 4.5 Å contact count). **It is
not, on this evidence, a deployable cross-family selector**, and should not be presented as
one. The selection-signal search is not closed by this result, but this particular signal's
scope is now known precisely rather than guessed.

## Reproduce

```
python3 scripts/analysis/phosphate_own_burial.py   # library; see this report's companion
                                                     # driver for the four tests as run
```
