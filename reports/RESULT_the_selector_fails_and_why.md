# RESULT: no oracle-free score selects the right-state samples. The salt-bridge feature family has a ceiling of rho ~ 0.2.

Date: 2026-12-17. Author: saifsyed08.
Design committed before any feature was computed: `b63c21d`,
`scripts/analysis/basin_selector.py`. Data: the 200 pretrained samples of
`RESULT_the_basin_is_reachable_the_failure_is_selection.md` (jobs 3684866-69).
No GPU time.

## Short version

The basin result showed the 7CIR conformation IS generated (0.824 Å best of 200,
chemically intact) and that Boltz cannot tell which samples are right. I
proposed that an oracle-free geometric score could. **It cannot.** Six
pre-committed oracle-free features were tested; the two that survived
multiplicity correction turn out, on controls, not to be state signals at all,
and the one apparent top-1 success is a steric clash.

**I was wrong in `RESULT_the_basin_is_reachable...` to write that the basin
result "rescues" the rescoring programme.** The basin result stands on its own —
the mode is generated. The selector built on the back of it does not work.

## Spearman rho against rmsd-to-7CIR, N = 200

| feature | rho | p | Holm p | |
|---|---|---|---|---|
| atypicality | +0.046 | 0.52 | 1.00 | pre-registered hypothesis, **refuted** |
| chem_intact | +0.062 | 0.38 | 1.00 | |
| clash | −0.003 | 0.97 | 1.00 | |
| phos_partners | +0.089 | 0.21 | 0.84 | |
| phos_arg_any | +0.202 | 4.1e-3 | **0.020** | survives — but see control 1 |
| pep_strain | −0.241 | 5.7e-4 | **0.0034** | survives — but see controls 1 and 2 |
| *arg5_dist* | *+0.177* | *0.012* | — | *SEMI-ORACLE ceiling* |

## The three controls that kill it

### 1. The survivors are SPREAD signals, not STATE signals

A score that selects a state must push **toward** one crystal and **away** from
the other. Both survivors push away from both, with the same sign:

| feature | rho vs rmsd(7CIR) | rho vs rmsd(7DYN) | verdict |
|---|---|---|---|
| pep_strain | −0.241 (p=5.7e-4) | −0.091 (p=0.20) | same sign — spread only |
| phos_arg_any | +0.202 (p=4.1e-3) | +0.107 (p=0.13) | same sign — spread only |
| atypicality | +0.046 (p=0.52) | −0.076 (p=0.28) | right shape, but noise |

They find samples far from the collapsed mode. Being far from the mode is only
*sometimes* toward 7CIR. **This, not |rho|, is the criterion a feature must pass,
and I did not pre-register it.** It is the correct criterion and the next
selector pre-registration will use it.

### 2. `pep_strain` is the chemistry gate leaking

rho(pep_strain, chem_intact) = −0.277 (p = 7.2e-5). Split by the gate:

```
  within the  51 INTACT samples: rho(pep_strain, rmsd) = -0.073  (p = 0.61)   GONE
  within the 149 BROKEN samples: rho(pep_strain, rmsd) = -0.298  (p = 2.2e-4)
```

The entire signal lives in the broken samples. `pep_strain` detects garbage.
Garbage scatters, and scatter sometimes lands nearer 7CIR. It is not a selector.

### 3. The one apparent success is a clash

Ranking by `phos_arg_any` ascending puts the 0.824 Å sample **first of 200**,
which looks decisive. Its phosphate-O to guanidinium-N distance is **1.99 Å**.
An N···O hydrogen bond is 2.7-3.2 Å; the 7CIR crystal's own SEP4:O3P-ARG5:NE is
**3.32 Å**. 1.99 Å is a steric violation, so the ranking is by severity of a
clash. (The covalent gate does not catch it: it checks backbone C-N and P-O
bonds, not non-bonded contacts.)

Re-ranked by the physically correct score — exclude d < 2.5 Å as impossible,
then rank by |d − 2.9| — **the 0.824 Å sample is excluded** and the selector
collapses:

```
  top-1   best rmsd 2.196   random best-of-1  2.234   gain +0.038 A
  top-5   best rmsd 1.790   random best-of-5  1.790   gain  0.000 A
  top-10  best rmsd 1.790   random best-of-10 1.594   gain -0.195 A
  per fold: top-1 beats the random mean in 1 of 4
```

This is the second time a minimum over a distance distribution has been
contaminated by clashes in this project; the first was noted and then repeated
here. It is now a standing rule.

## The ceiling, which is the result worth keeping

`arg5_dist` encodes the answer: ARG5 is the partner in the 7CIR crystal. As a
*ceiling* it should dominate every generic feature. It does not — **rho = +0.177,
weaker than the generic `phos_arg_any` at +0.202.**

So knowing which arginine is correct buys nothing. **The whole salt-bridge
feature family tops out around |rho| ~ 0.2 against a 2.2 Å mean error**, and no
amount of refinement inside it will produce a selector. The binned means show
the same thing — a real, monotone, useless trend:

```
  d < 2.5 (clash)      5/200   mean rmsd 1.901
  2.5-4.0 (bridge)    49/200   mean rmsd 2.185
  4.0-6.0 (loose)    133/200   mean rmsd 2.245
  d > 6.0 (unpaired)  13/200   mean rmsd 2.406
```

0.5 Å of spread across the whole feature range, against a 2.2 Å error.

## What this says about where a selector could come from

Control 1 generalises: a single scalar read off one structure is being asked to
answer a question about **which of two hypotheses** the structure resembles.
Nothing in the feature is told that there are two. The only scores with the
right shape are comparative ones — a structure scored against both candidate
states — and that is a two-template problem, not a one-score problem.

That is not a free lunch: at prediction time the second template is exactly what
is unknown. But it does say the next attempt should not be another scalar.

## Pre-registered hypothesis that failed, recorded as such

`atypicality` (mean peptide Cα RMSD to the rest of the ensemble) was predicted
in advance to give a NEGATIVE rho, on the argument that the model collapses onto
a majority mode that is wrong, so being an outlier should predict being right.
**rho = +0.046, p = 0.52. Refuted.** It is the only feature whose signs against
the two truths have the state shape, which is a tempting thing to over-read at
p = 0.52, so it is recorded here as noise.

**Reproduce:** `python scripts/analysis/basin_selector.py --a 7cir --b 7dyn --arms <four blocks>`


---

# CORRECTIONS 2026-12-17 (raised by saifsyed08, all three upheld)

## C1. The opposite-sign requirement was wrong. Withdrawn.

I claimed a selector must show opposite-sign correlations against the two
references. **That is not necessary.** What a state selector must predict is the
RELATIVE error, Δ = rmsd(A) − rmsd(B). A feature can correlate with Δ while
correlating with both absolute errors in the same direction — e.g. −0.5 against
A and −0.1 against B moves Δ without ever changing sign. The sign test is kept
as a **diagnostic of why** a feature moves, not as a validity criterion.

Evaluated directly on Δ, the negative conclusion survives, for a better reason:

| feature | rho vs A | rho vs B | **rho vs Δ** | p | sign |
|---|---|---|---|---|---|
| atypicality | +0.046 | −0.076 | **+0.133** | 0.061 | opposite |
| chem_intact | +0.062 | −0.001 | +0.026 | 0.71 | opposite |
| clash | −0.003 | +0.199 | **−0.137** | 0.052 | opposite |
| phos_partners | +0.089 | −0.041 | +0.049 | 0.49 | opposite |
| phos_arg_any | +0.202 | +0.107 | +0.089 | 0.21 | same |
| pep_strain | −0.241 | −0.091 | −0.054 | 0.44 | same |
| *arg5_dist* | *+0.177* | *+0.131* | *+0.063* | *0.38* | *same* |

**Nothing is resolved on Δ.** Note the reversal this correction produces: the two
features that survived Holm on *absolute* error (phos_arg_any, pep_strain) are
the two LEAST predictive of Δ, while the two closest to significance on Δ
(`clash` −0.137, `atypicality` +0.133) are the ones the absolute test discarded.
Testing the wrong quantity ranked the features almost exactly backwards. The
`basin_selector.py` gate has been relabelled a diagnostic accordingly.

## C2. Backbone recovery is not structural validity. The headline was overstated.

The 0.824 Å sample's worst non-bonded heavy-atom contact is **1.29 Å** — a severe
clash, worse than the 1.99 Å phosphate-arginine contact reported above. A full
scan over all peptide-involving non-bonded pairs gives:

```
  covalent gate passed            51/200
  no non-bonded contact < 2.2 A   15/200
  BOTH (fully valid)               2/200
```

| quantity | value |
|---|---|
| best **backbone** recovery, all 200 | **0.824 Å** (clashing) |
| best over covalent-gate passers | 0.824 Å (same sample) |
| best over clash-free samples | 1.633 Å |
| **best over FULLY VALID samples** | **2.492 Å** — and that sample is nearer 7DYN (1.482 Å) |

**The two claims must be separated. The 7CIR backbone is reachable at 0.824 Å;
a physically valid structure in the 7CIR basin was NOT produced in 200 samples.**
`RESULT_the_basin_is_reachable_the_failure_is_selection.md` is amended to say so.
The covalent gate and the clash gate are near-independent (2 observed against 3.8
expected), so passing one says little about the other.

## C3. The negative result applies to the six features tested, not to a family.

`arg5_dist` is a **semi-oracle proxy** — minimum distance to the crystal's partner
arginine — not a mathematical ceiling on what any feature could achieve. Its
weakness shows that *this particular proxy* is weak, not that the family is
capped. The actual ceiling is the error itself: rho(true rmsd, Δ) = **+0.497**
against arg5_dist's +0.063. The claim is therefore restricted: **these six
oracle-free features do not select the state.** A different feature class may.
