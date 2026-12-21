# Agenda for Ernest, Monday 11 AM (Zoom, rescheduled from 2 PM)

**Context from his Dec 18 email and the prior call, so this agenda leads with the right thing:** he wants to go deeper on forcing the phosphopeptide into the correct conformation by any means available, then compare Boltz's own confidence on that forced structure against its default top-ranked prediction. He named contact/distance restraints specifically. That is the item to lead with — the dataset-ceiling discussion below is real but secondary unless he raises scope himself.

Assembled 2026-12-19. Ordered by what changes a decision, not by when it was found.
Nothing here has been sent.

## 1. The dataset ceiling — the item most likely to change the project's direction

- **`n_families = 1` for training.** Every fine-tune run on LS6 is `4nny-4nnx`. There has
  never been a cross-validation of any kind, and `finetune_capacity.py --pair` takes exactly
  one pair.
- **One clean transfer pair for evaluation** (3FQT/3FQU). 4NO0/4NO2 is retired (LILRB1 in one
  member only); 4NO5/4NO3 is sensitivity-only; 3FQW/3FQX and 5IEK/5IEH are non-responders
  below the error floor.
- **Expansion is +6 class I structures**, not a transformation: `3bgm`, `3bh8`, `3bh9`,
  `3bhb`, `3fqr` (HLA-A2, pre-cutoff) and `7s8e` (HLA-B7, post-cutoff). The 29 unused
  citrulline MHC structures are **all class II**; there are **zero** unused class I citrulline
  entries.
- Untapped and cheap to census: **within-crystal altloc pairs**, which is how 1OGT, 5IB3,
  5IB4 and 5DEG were found.

**The question for him:** is a one-family fine-tune with a one-pair transfer test a result we
can publish, or does the design need a different data source before more compute goes in?

## 2. Exposure: the post-cutoff labels hold only on release date

Every "post-cutoff" structure was **deposited before** 2021-09-30 — 7S8A and 7S8F by thirteen
days — and released 2022-03-09 or 2022-11-02. Boltz-1 trains on release date, so the labels
are correct, but they would invert entirely under deposition date.

Consequence we had backwards: the five post-cutoff pairs are the **only** records genuinely
unseen by the pretrained model, and two of them (7CIQ/7CIR, 7CIQ/7DYN) are the most
responsive pairs we have. They are the only honest generalisation test available.

## 3. Our entire benchmark is the `--no_potentials` configuration — and it could not have been otherwise

The hydra training/eval path cannot run Boltz's steering potentials at all: only
`inference.py:202` passes `compute_constraint_features`, so `symmetric_chain_index` is absent
and the first potential raises `KeyError`. Documented 2026-12-12; confirmed this week that
`guidance_update` alone fails the same way, which had been listed as untested.

Fixed this week (featurizer emits the chain and residue constraint keys under
`BOLTZ_EVAL_POTENTIALS`; numerical equivalence with the flag off verified **exactly**,
100/100 samples bitwise identical). With it on, two of seven potentials are live.

**Measured result, exploratory (n=50, one seed):** turning them on changes nothing —
B0 14/50 → 13/50, B1 6/50 → 6/50, mean RMSD 2.322 → 2.321 Å.

**And the mechanism is clean:** `ConnectionsPotential` has `lower_bounds = None`, so it only
penalises distances **above** 2.0 Å. Zero of fifty restrained bonds ever exceed that, in
either record, on any of the six bonds. Our violations are **compression** — down to 0.788 Å
against a 1.33 Å crystal bond. The potential that could fix that is `PoseBusters`, which takes
both bounds and is one of the four that need `residue_constraints`.

**The question for him:** worth running the native `boltz predict` path (all seven potentials,
sampler preset already matched, no code change) to get the first measurement of Boltz-1 as
shipped on this system?

## 4. A data bug with three symptoms

`chain_1`/`atom_1` are inverted in **116 of 116** processed structures that carry connections —
zero valid as stored, zero ambiguous. Those connections are exactly the peptide bonds flanking
each modified residue. The inversion explains the steering crash, the missing dump metadata for
7CIR/7CIS/7DYN (`KeyError: np.int32(3111)`), and restraints that would have pointed at a
heavy-chain self-pair. Fixed at read time; fixing it at source would need a regeneration and
its own equivalence check.

## 5. Resolution weighting — his own suggestion, with the number corrected

Per-residue deviation correlates with B-factor at **r = 0.78–0.94** across pairs. Restricting
7CIQ/7CIR to the better-resolved half (B < 25 Å²) gives **0.206 Å** against 1.867 Å unfiltered.
The effect is threshold-dependent — B < 40 still gives 1.751 Å — and the poorly resolved
residues are also where the conformational change lives, so weighting by coordinate uncertainty
is likely better than excluding residues. **3FQU position 5 is SEP at occupancy 0.50**, B(CA)
45.7, side-chain B 77.3.

## 6. Sampling methods, read rather than skimmed

- **AF3-ReD** (JACS Au 2026): repulsion against previously completed structures, sequential,
  **no particle resampling**, so it is compatible with our keyed-noise pairing where ConforMix
  is not. Ported; but its published `n_smooth = 10` smoothing **annihilates the bias on a
  9–12mer** (measured: exactly zero), so we run groove-aligned with `n_smooth = 2`.
- **APE-Gen2.0**: adds PTMs **after** backbone sampling, so it cannot respond to the
  modification at all. That makes it a strong **unconditioned-prior control**, not a baseline
  competitor — the control our design has never had.
- **ConforMix**: demoted; its distinctive component is the one our sampler refuses.
- **Pair representation scaling**: lowest priority; +0.007 TM externally, and it *narrows*
  the ensemble.

## 7a. Selection, worked on since this agenda was assembled -- a retraction and a real result

Added 2026-12-21, after item 3's `--no_potentials` finding above. Directly answers his own
question from the prior call (compare confidence against a forced structure, i.e. is this
generation or scoring) with the sharpest version yet of "it's scoring, and here's a partial
fix":

- **A clustering claim from this run was made and then retracted the same night.** An initial
  finding that 9/200 7CIR-conditioned samples formed a genuine mode near the crystal (0.2
  percentile against a random null) failed its own adversarial check: the null was wrong --
  tested against every one of the 200 samples as an alternative center, not just random
  subsets, the same group lands at the 77th percentile. Retracted before being reported
  further; the written retraction is in the repo.
- **A different, working signal replaced it.** Boltz's own confidence cannot rank samples
  within one peptide's ensemble better than chance (31 better / 29 worse, median 0.000 --
  already known, re-confirmed this applies to exactly this question). A SASA burial feature at
  the peptide's exposed phosphosite (P6 for this family) correlates strongly with which state a
  sample actually resembles (rho -0.75). Extended to a 4-position burial shape, clustered with
  no crystal reference and labeled by which conditioning arm's own samples are the majority in
  each cluster (fully oracle-free -- needs no reference structure, only knowing which batch a
  sample came from): the resulting filter contains the actual best structure in the whole
  200-sample ensemble, while discarding the worse ~30%, on BOTH families tested so far
  (7CIR/7DYN and 4NNX/4NNY). It fails on a third family (3FQT/3FQU) in a way that's predictable
  in advance from the crystal structures alone, before spending any sample compute.
- **Honest limit, worth stating to him directly:** the ranking direction inside the kept
  cluster was calibrated using crystal truth in these specific families. The filtering step
  is oracle-free at inference; the calibration that tells it which way to point is not yet
  shown to transfer to a family with no solved structure at all. Two of five families have been
  checked; the other two (EPRSPSHSM, RQASIELPSMAV) have no sample dumps yet.

## 7. Two things to settle with him

- **Boltz-1 vs Boltz-2** — we are building on a model a generation behind, and the pair-scaling
  paper benchmarks on Boltz-2.
- **The AF3 licence**: weights only if received directly from Google, no redistribution, and
  **outputs may never train a structure-prediction model**. So AF3 predictions can never be
  fine-tuning targets; scoring AF3 against crystals is fine. Worth stating explicitly before
  anyone proposes distillation.
