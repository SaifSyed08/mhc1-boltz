# PRE-REGISTRATION: does the same Pairformer update that buys recall also cause transfer damage?

Date: 2026-12-18. Author: saifsyed08. **Written before any of this compute is run.**
Follows `RESULT_splice_parts_the_pairformer_carries_it.md` (commit `2f5b75a`), which
localised fine-tuning's recall gain on the **trained** pair to `pairformer_module`
(only_ 98.5% sufficient, without_ 1.1% retained) and showed the three other parts
are individually neither, including `recycle`, which moved most of all.

**The objective is an intervention, not an explanation.** The result that matters is
whether some subset of the Pairformer can be fine-tuned to keep the recall gain while
leaving transfer intact. Everything below is in service of that.

## Q1 — Is the carrier of recall also the carrier of damage?

Run the eight existing `only_`/`without_` arms on transfer pairs, not just 4nny/4nnx.

**Pairs.** Trained: `4nny/4nnx`. **Transfer (pre-cutoff, never fine-tuned):**
`3fqt/3fqu`, `3fqw/3fqx`, `4no0/4no2`, `4no5/4no3`, `5iek/5ieh`. The post-cutoff
pairs (`7s7e/7s7f`, `7ciq/7cir`, `7ciq/7dyn`, `7rzd/7rzj`, `7s8f/7s8a`) are a
**different category** — unseen in pretraining as well as fine-tuning — and are
reported separately and **never pooled** with the transfer set.

**Anchors, matched.** Every arm takes diffusion from `base`, so the anchors must too:
(a) pure pretrained, (b) whole donor trunk + base diffusion (the `FP` arm). Both run
on the same pairs, same seeds, same sample count. Reported as absolute displacement
RMSE **and** as a change against each anchor. The existing 0.97 pretrained figure was
read off three concordant arms, not a dedicated run; this replaces it with one.

**Uncertainty.** ≥4 BOLTZ_SEED blocks per arm per pair (keyed noise gives disjoint
independent noise fields across seeds). Report per-block values and the spread; refuse
to pool blocks that disagree on `d_xtal` or `n_pos`, as `basin_at_n200.py` does.

**Pre-registered decision rule.** Define, per part *p*:
`recall_gain(p) = RMSE_base − RMSE_only_p` on 4nny/4nnx, and
`transfer_damage(p) = RMSE_only_p − RMSE_base` averaged over the five transfer pairs.
- **H1 (same updates):** the part maximising `recall_gain` also maximises
  `transfer_damage`, and `without_p` removes both together. → selective fine-tuning
  of whole parts cannot work; go to Q2.
- **H2 (dissociable):** some part has `recall_gain` > 50% of the whole-trunk gain while
  `transfer_damage` < 25% of the whole-trunk damage. → a part-level fix exists.
- Stated now: I expect H1, because the trunk splice already attributed 96.3% of the
  gain and 124% of the damage to the same bucket. **An H1 result is not a null** — it
  is what sends this to the block level.

## Q2 — Subdivide the Pairformer

**Split rule, fixed now:** contiguous thirds **by layer index** of
`pairformer_module`, not by tensor name — `early` = first third of the layer stack,
`mid` = second, `late` = final third, with any non-layer tensors assigned to the third
containing the layers they act on, and the partition asserted to cover every key
exactly once (the parent script's guard).

**Parameter counts, not tensor counts.** The previous report's "2544 of 2869 tensors"
is a tensor count and overstates how coarse the localisation is in one direction and
understates it in another. Report `numel` per part and per block, the fraction of
trunk parameters, and gain per million parameters as a secondary normalisation. The
primary remains the raw sufficiency/necessity contrast.

**Interactions.** Singles are not enough: the trunk splice was already sub-additive
(FP + PF = −0.8728 against FF's −0.7663). Run all three singles **and** all three
pairs, in both families — `only_{E,M,L,EM,EL,ML}` and `without_{...}` — 12 arms.
Pre-registered sub-additivity test: `only_{A+B} − (only_A + only_B)`, reported with
its sign, for each pair of blocks. A large interaction term means block-level
attribution is not decomposable and the fix must be searched, not computed.

**Run on both recall and transfer**, with the same anchors and ≥4 seeds.

## Q3 — The prospective test, if Q2 dissociates

If some block subset satisfies H2 at block level, then **fine-tune only that subset
with the rest frozen** and evaluate on families held out from that fine-tune. This is
the only part of this plan that is prospective; it is pre-registered here so the
held-out set is fixed before any selective fine-tune is trained:
**held out = `3fqw/3fqx`, `4no5/4no3`, `5iek/5ieh`**, chosen now and not used for any
block-selection decision. Blocks are selected using **only** `4nny/4nnx` (recall) and
`3fqt/3fqu`, `4no0/4no2` (damage). The freeze must be verified tensor-by-tensor, as
`ft_4nny-4nnx_s20261214_frozentrunk` already does (`[freeze] verified: all 2863 frozen
tensors unchanged`).

## Also in this batch

**Score `runs/captest/ft_4nny-4nnx_s20261214_frozentrunk/final.ckpt`**, which has
existed and been freeze-verified since 2026-12-14 and has never been scored. It is the
complement of this whole experiment — trunk frozen, everything else trained — so it
bounds how much recall is reachable *without* touching the Pairformer at all.
**If it recovers the gain, that is an alternative route to recovery, and it does not
invalidate the Pairformer localisation or make the transfer question moot.** The
localisation says where *this* fine-tune's gain lives; a frozen-trunk success would say
a different route also exists, and both routes still have to be checked for transfer
damage. Q1, Q2 and Q3 proceed either way.

## Stopping conditions and what would refute the programme

- If the pretrained anchor does not reproduce ≈0.97 on 4nny/4nnx, the earlier result's
  reference was wrong and **this analysis stops** until that is resolved.
- If transfer damage is not reproducible across seeds (spread comparable to the effect),
  no localisation claim is made at all.
- If `only_pairformer` does not reproduce 0.504 on 4nny/4nnx within seed spread, the
  parent result does not replicate and nothing downstream is reported.
- Chemistry: all RMSEs are over samples of which ~half fail the covalent gate. Every
  headline number is reported **twice** — all samples, and covalent-gate passers only —
  and if the two disagree in sign, neither is claimed.

## What this cannot show

The fine-tune is one pair in one family at ~1e-3 relative weight change. Nothing here
generalises to a larger or differently-targeted fine-tune, and Q3's prospective test is
the only evidence that would bear on a real fix.

---

## AMENDMENT 1 — seeds are staged, not run as a full grid (2026-12-18, before submission)

The body above asks for ≥4 BOLTZ_SEED blocks per arm per pair. The full grid is
12 arms × 6 pairs × 4 seeds ≈ 77 GPU-hours, which is not a sensible first spend when
the effect has not yet been located on transfer pairs at all.

**Staged instead, with the criteria unchanged:**
- **Pass 1 (submitted now):** all 12 arms × 12 records × 50 samples at a **single**
  seed. Locates the effect. **No uncertainty claim and no H1/H2 decision may be made
  from Pass 1 alone** — the decision rule requires the seed spread.
- **Pass 2:** three further seeds, on the arms Pass 1 shows carry the effect plus both
  anchors. Only then are H1/H2 evaluated.

This is a change to the *order and cost* of the measurement, not to the metric, the
pair sets, the anchors, the decision rule, or the stopping conditions. Recording it
here before submission so the deviation is visible rather than silent.

**Pairformer structure, measured before Q2 (job output 2026-12-18):** 48 layers,
indices 0..47, uniform at 3,070,848 parameters each, **zero** non-layer tensors. The
pre-registered contiguous-thirds split is therefore exact and needs no judgement:
`early` 0..15, `mid` 16..31, `late` 32..47 — 848 tensors and 49,133,568 parameters
each.
