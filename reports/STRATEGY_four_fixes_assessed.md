# The four proposed fixes, assessed against what we have measured

Written 2026-12-13, after the deadline moved to Tuesday 2026-12-23.
Literature agent still running; this is my own assessment and will be revised.

## The two facts that constrain every option

1. **The crystal displacement direction is absent from Boltz's ensemble.** Not
   merely unselected — absent. For 7 of 9 pairs the best-aligned single sample
   pair is no better than the best *within-state* pair. For 7CIQ→7DYN the crystal
   moves 7.32 Å and the mean predicted projection along it is 0.23 Å.
2. **Elastic-network linear response does not know the direction either.** Four
   force models (side-chain vector, nearest cation, groove-outward, backbone
   normal) against two nulls (random direction, random site), nine pairs, 36
   tests: mean |cos| 0.140–0.283 against nulls of 0.236/0.144–0.230. One hit in
   36, which is chance. **Saif's "inverse Hessian × induced force" is dead in its
   elastic-network form** — for the cost of one 6-second script.

Fact 1 kills every selection-based fix. Fact 2 kills the cheapest physics prior.
What remains is **conditioning**, **generation**, or **training**.

## The uncomfortable implication

All four proposals assume there is a latent state-sensitivity to amplify, widen
or redirect. Fact 1 says there may be nothing there to act on. If the phosphate
genuinely does not enter the conformational decision, then amplification
amplifies noise, widening the ensemble adds isotropic variance, and partial
diffusion resamples the same wrong conditional. **Only training creates a
sensitivity that does not exist.** That should be said plainly rather than
discovered in nine days.

But Fact 1 was measured on *final structures averaged over independent samples*,
which mixes the seed difference with the state difference. That is a real loophole
and it is cheap to close — see Experiment 1.

## Assessment of the four

### 1. Chemical-state amplification — **NOT REFUTED, and testable decisively**
This is classifier-free guidance on chemical state: `eps = eps_mod + w·(eps_mod −
eps_unmod)`. It is the best of the four, for a reason that is not obvious.

With the **same noise seed**, the only difference between a phospho and an
unphospho run is the input features. So any output difference is *caused* by the
phosphate. Our measurement averaged over all (i, j) sample pairs, so a systematic
state effect would have been buried under sampling noise. I checked whether
existing runs are seed-aligned by index — ratios of same-index to cross-index
distance are 0.55, 0.86, 0.97, 0.98, 1.06, i.e. **not reliably aligned**, so this
cannot be settled from data on hand.

**Risk:** CFG with a large weight is known to distort geometry, and we already
have a 42–51% backbone defect rate at the modified residue. Amplification could
make that much worse. Any amplified run must be gated on bond validity.

### 2. Physics-guided diffusion — **DOWNGRADED**
The elastic-network version is dead (Fact 2). A real force-field version is still
blocked on phospho parameters (AMBER `phosaa10.xml` does not ship with OpenMM
8.3.1). Boltz's own `--use_potentials` already rescues the phosphoester bond but
not the backbone, so the existing physics term helps local chemistry and not
conformation. A crude Coulomb term for a dianionic phosphate is implementable but
I would not expect it to produce a 7 Å peptide rearrangement.

### 3. Pair-representation scaling — **CHEAP, LOW PRIOR**
Targets the right phenomenon: the AF3-phosphorylation preprint independently finds
these models "predominantly aligned with dominant structural states." But if the
correct mode is *absent* rather than *low-probability*, broadening the
distribution adds variance in every direction except the one we need. Worth one
run precisely because it is nearly free, not because it is likely.

### 4. Partial diffusion — **INFRASTRUCTURE, NOT A FIX**
Holding the MHC and anchors fixed while resampling P5–P7 does not add state
information. Its real value is elsewhere, and it is substantial: it concentrates
sampling where all the action is (every informative pair's displacement is at
P4–P7), and it is the natural delivery mechanism for options 1–3. Also plausibly
mitigates the backbone defect by not re-diffusing geometry that is already valid.

## What I would actually run, in order

**1. Paired-seed differencing (decisive, ~1 GPU-hour).** Predict both members of
every pair with an *identical fixed noise seed*, so the only difference is the
input. Then ask whether the difference field aligns with the crystal's better than
a seed-swapped control. **This single experiment decides options 1 and 3 together**
— if no systematic signal survives seed-matching, amplification has nothing to
amplify and the project should go straight to training. The stronger version is to
instrument the denoiser and dump `eps_mod − eps_unmod` per timestep, which says
*when* in the trajectory the signal appears or dies.

**2. Ligand decomposition (hours, YAML only).** Keep a standard `SER` at the
phosphosite and attach the phosphate as a separately bonded ligand chain. This is
the only proposal that attacks the defect we have actually measured — the 42–51%
backbone damage — and the Boltz maintainer states the ligand path "preserved
internal geometry much better" (#518, #350). It also restores a real residue
identity and a valid backbone frame, and makes the phosphate bond *inter-chain*,
so the restraint tooling that already works here becomes applicable.

**3. Counterfactual contrastive fine-tuning on a real held-out split (days).**
The only option that creates a sensitivity rather than amplifying one. We have 10
sequences deposited in both states — a minimal-pair dataset. The missing piece has
always been measurability: every phospho structure is in TRAIN. Hold out 4 pairs,
train with an objective that *penalises producing the same structure for both
members*, and the result becomes interpretable for the first time. With nine days
this is now feasible, and it is the only route to Ernest's "generalizable fix."

**4. Partial diffusion**, as the delivery mechanism for 1–3 rather than alone.

**5. Pair-representation scaling**, as a cheap freebie alongside 1.

## Two free analyses that should happen first
* **Per-residue cosine** instead of whole-field. A field-level cosine can be
  carried by one well-predicted position; 4NNY/4NNX's 0.743 may be one lucky
  residue. Free, on existing data.
* **Replicate 4NNY/4NNX at a second seed.** One job. If 0.743 does not reproduce,
  the only apparent success in the benchmark dissolves and nothing needs
  explaining.

## A note on the comparison that tempts me and that I will not make
The ANM random-direction null averages |cos| 0.236 while Boltz's own mean cosine
is 0.145, which invites "a random force beats Boltz." That is not a fair
comparison: the null is a mean of *absolute* cosines over smooth collective
elastic modes, which are generically better aligned with any real displacement
field than a difference of two noisy samples. Noted because it is suggestive, not
asserted.
