# Matched-noise state contrast: the instrument, and the baseline it replaces

**Status 2026-12-13: the instrument is built and verified; the keyed measurement
has NOT landed yet (job 3675718 queued). Nothing here is audited. Nothing has
been sent to Ernest or Dima.** The baseline numbers in §4 are from the existing
unkeyed run and are reported because they independently reproduce a published
table through a separate code path.

## 1. The question every previous paired measurement could not ask

Does phosphorylation *itself* move the peptide, in this model?

Every attempt so far compared an unmodified record's ensemble against a
phosphorylated record's ensemble. That comparison varies two things at once,
and the second one is large. `RETRACTION_selection_not_ruled_out.md` §4 recorded
the reason and then nothing was done about it:

> Same seed is not matched noise when phosphorylation changes the atom count.
> The phospho peptide carries four extra atoms (`P`, `O1P`, `O2P`, `O3P`), so an
> identically seeded run consumes the RNG stream differently and the shared atoms
> do not receive the same noise.

Upstream draws noise as `torch.randn(shape)` — by **position in a stream**.
Insert four atoms and every atom after them gets different noise. So "same
`BOLTZ_SEED`" has never meant matched noise across a state pair, and the
chemistry term has been sitting underneath a complete re-draw of the noise field
against a same-recipe run-to-run median of **0.171 Å**. That is the same order as
the effects being chased, and it is why `RESULT_oracle_controlled.md` found the
*within*-state oracle beating the *cross*-state oracle for our own target: the
apparent state signal was ensemble diversity.

## 2. The instrument: noise as a function of atom identity

`src/keyed_noise.py` makes the noise field

    noise[sample, atom, component] = f(seed, stream, sample, atom_key, component)

where `atom_key` hashes the atom's **chain, residue index and name**. Two runs
sharing a seed then receive bit-identical noise on every atom they share,
whatever else differs — atom count, atom order, residue identity at the modified
site. The phosphate atoms draw their own noise from the same field and nothing
else moves.

Consequence, and it is the whole point: for a coupled pair,

    d_pred[k] = peptide(B, sample k) − peptide(A, sample k)

is **not a difference of two draws**. It is the effect of adding the phosphate
with the noise held fixed, and its null is zero by construction rather than by
assumption.

Seven properties, each named with the bug it catches, in
`tests/test_keyed_noise.py`: determinism; order invariance; **count invariance**;
exact standard normality (moments, plus KS 0.0040 against a 0.0073 critical
value); collision freedom; hetero-chain invariance; disjoint padded/real key
spaces. Six mutants — noise keyed on position, components sharing a draw, samples
sharing a draw, raw deposition indices, chain-ranked-but-residue-not, and
chains-collapsed — are each **required** to be caught, so the suite licenses
something.

Wired in by `patches/keyed_noise_patch.py` behind `BOLTZ_KEYED_NOISE`, default
off, declared as the **fifth** `boltz-src` patch state by name. It refuses
`fk_steering` (Feynman–Kac resampling permutes trajectory rows mid-run and would
break the sample correspondence), colliding keys, and multi-record batches,
rather than silently decoupling.

## 3. Verifying the coupling instead of assuming it — and what that found

`scripts/check_pair_coupling.py` asks, per pair and before any GPU time, what
fraction of atoms actually share a key. The first run said **0.729 for
7rzd/7rzj** while 7ciq/7dyn sat at 1.000.

The cause was not structural. The three chains that reach the model are
identical across the whole EPR family — heavy 275 residues / 2255 atoms, β2m
100 / 836, peptide 9 — but the deposits interleave **different numbers of
discarded water, ion and cryoprotectant chains** between them:

| record | chains | kept | peptide `asym_id` | peptide `res_idx` |
|---|---:|---:|---:|---:|
| 7rzd | 7 | 3 | 6 | 379 |
| 7rzj | 4 | 3 | 2 | 375 |
| 7s8f | 8 | 3 | 7 | 380 |
| 7s8a | 11 | 3 | 10 | 383 |
| 7ciq | 3 | 3 | 2 | 376 |
| 7dyn | 3 | 3 | 2 | 376 |

So the raw indices carry deposition bookkeeping, and **7ciq/7dyn coupled
perfectly only because neither deposit happens to carry a hetero chain** — luck,
not a property of the method. Keys are now built from the chain's ordinal among
the *kept* chains and the residue's index from its own chain's start. Both are
invariant to interleaved heteroatoms and both are computable per record with no
pair-level correspondence, which keeps this out of the defect class in
`AUDIT_correspondence_defects.md`.

Deliberately **not** anchored on the first *resolved* residue: resolution differs
between deposits of one construct (7dyn's β2m resolves 99 of 100 starting at
offset 1 where 7ciq's resolves all 100), so a resolved-rank anchor would shift
one member of a pair against the other.

**Result, all 11 benchmark pairs:**

| pair | d_xtal | cover | unshared atoms |
|---|---:|---:|---|
| 7rzd/7rzj | 0.084 | 1.000 | the 4 phosphate atoms |
| 5iek/5ieh | 0.113 | 0.999 | phosphate + 6 Arg side-chain atoms resolved in one deposit only |
| 7s7e/7s7f | 0.143 | 1.000 | the 4 phosphate atoms |
| 3fqw/3fqx | 0.145 | 1.000 | the 4 phosphate atoms |
| 7s8f/7s8a | 0.290 | 1.000 | the 4 phosphate atoms |
| **4no5/4no3** | 0.504 | **0.913** | **274/277 — does not couple, excluded** |
| 3fqt/3fqu | 0.755 | 1.000 | 4 phosphate atoms, at peptide residue 4 (P5) |
| 4nny/4nnx | 1.698 | 1.000 | the 4 phosphate atoms |
| 7ciq/7cir | 1.843 | 1.000 | the 4 phosphate atoms |
| **7ciq/7dyn** | **2.314** | **1.000** | **8 — phosphates at peptide residues 3 and 5 (P4 and P6)** |
| 4no0/4no2 | 2.540 | 0.999 | phosphate + 16 side-chain atoms |

**10 of 11 couple at ≥ 0.999, and in every one the unshared atoms are the
modification itself.** The phosphate positions recovered independently from the
topology agree with the literature: P4+P6 for 7dyn, P5 for 3fqu. The side-chain
differences in 5iek and 4no0 are genuine disorder between deposits and correctly
receive their own noise.

4no5/4no3 is **excluded** rather than scored. Its cause is not yet identified.

## 4. The baseline this replaces, measured with the new statistic

`scripts/score_state_contrast.py` on the existing **unkeyed** arm
`runs/eval_val99/pb_off` (job 3674992, 21 records, 10 samples, drop-leaving
state). One common groove frame of 180 shared α1/α2 Cα, every sample superposed
on the pair's shared truth groove. The statistic is the signed **projection** of
the predicted displacement on the crystal's, RMS-normalised to Å — never a
cosine, per `LIVE.md` (a cosine is scale-free and its per-position null is 0.95
by construction).

| pair | regime | rms_xtal | mean proj | SE | +/n | sign p | recovered | within | \|dpred\| |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4no0/4no2 | responsive | 2.540 | 0.259 | 0.173 | 7/10 | 0.34 | 0.102 | 0.481 | 1.313 |
| **7ciq/7dyn** | responsive | **2.314** | **0.010** | 0.142 | 6/10 | 0.75 | **0.004** | 0.548 | 0.687 |
| 7ciq/7cir | responsive | 1.843 | 0.203 | 0.156 | 8/10 | 0.11 | 0.110 | 0.619 | 1.095 |
| **4nny/4nnx** | responsive | 1.698 | **0.872** | 0.090 | **10/10** | **0.0020** | **0.513** | 0.316 | 1.014 |
| 3fqt/3fqu | marginal | 0.755 | 0.011 | 0.038 | 6/10 | 0.75 | 0.015 | 0.183 | 0.314 |

Controls (phosphorylation does **not** rearrange these peptides; criterion is
inverted — `|dpred|` must stay small):

| pair | rms_xtal | mean proj | \|dpred\| |
|---|---:|---:|---:|
| 7s8f/7s8a | 0.290 | −0.012 | 0.316 |
| 3fqw/3fqx | 0.145 | 0.071 | 0.585 |
| 7s7e/7s7f | 0.143 | −0.021 | 0.360 |
| 5iek/5ieh | 0.114 | 0.025 | 0.658 |
| 7rzd/7rzj | 0.084 | 0.005 | 0.327 |

**The `rms_xtal` column independently reproduces `RESULT_the_benchmark.md`'s
`d_xtal` column** (2.540, 2.314, 1.843, 1.698, 0.755, 0.504, 0.290, 0.145, 0.143,
0.113→0.114, 0.084) through an unrelated code path. That is the one claim here
that is already corroborated.

Three readings, all consistent with what the project already knows:

* **For our target the state contrast is 0.4% of the crystal displacement**
  (0.010 Å against 2.314 Å), 6 of 10 samples positive, p = 0.75. Indistinguishable
  from no response.
* **4NNY/4NNX is the sole case that works**, and now with a test rather than an
  impression: 10 of 10 samples positive, p = 0.0020, 51% of the displacement
  recovered, and it is the only responsive pair whose state difference exceeds
  its own `within` ensemble wander (0.872 vs 0.316). Still unreplicated at a
  second seed.
* **Specificity is weak but not absent**: mean `|dpred|` is 0.884 Å on
  responsive/marginal pairs against 0.482 Å on controls, a ratio of 1.84×. The
  model does move the peptide more where the crystals move, but mostly in the
  wrong direction.

### A control of my own that could not fire, and is withdrawn
The first version reported a `decoupled` column — the same projection over all
`i ≠ j` sample pairs — as the headline control. On all eleven rows it agreed with
the coupled column to three decimals. That is algebra, not a weak signal: both
means reduce to `<mean(B) − mean(A), u>`. **Coupling does not change the
estimate.** It changes the dispersion, and therefore the standard error and the
validity of the paired sign test. The column is now a variance-reduction ratio
and `SD(within)` carries the effect size. Same defect class as the two vacuous
self-checks already in the run-hygiene ledger; caught this time by running the
scorer on existing data before trusting it.

## 5. What the keyed run decides, stated before it lands

`STRATEGY_four_fixes_assessed.md` put it correctly: if no systematic state signal
survives noise-matching, then chemical-state amplification has nothing to
amplify and ensemble-widening adds variance in every direction except the one
needed. So, pre-registered:

* **If coupled `mean proj` is ≈ 0 with a tight SE** for 7ciq/7dyn, the phosphate
  does not enter the conformational decision at all, and every amplification-style
  fix is dead for a reason rather than by assumption. The remaining route is
  conditioning content or training.
* **If coupled `mean proj` is small but reliably positive** (sign test clears,
  SE shrinks relative to unkeyed), there is a weak real channel, and amplifying it
  at inference becomes the obvious intervention — training-free, so the
  train-leakage problem that makes fine-tuning uninterpretable here does not
  apply.
* **The controls must stay quiet either way.** A fix that raises `|dpred|` on
  7rzd/7rzj, 7s7e/7s7f, 3fqw/3fqx and 5iek/5ieh — where the crystals agree to
  0.084–0.145 Å — is manufacturing motion, not recovering it.

The `varred` column is the direct test that coupling did what it claims: the
unpaired dispersion over the paired dispersion should exceed 1.

## 6. Limits
* 10 samples per record. The sign test is exact but n = 10 bottoms out at
  p = 0.002, and SEs are crude.
* All records are train-or-validation era, so no absolute accuracy claim. This
  measures the state *contrast*, which is a within-record comparison and is not
  protected from memorisation of either pose.
* 4no5/4no3 excluded (cover 0.913, cause unknown). Two further pairs sit below
  the crystal-form floor and cannot answer a direction question at all.
* Keyed noise is a *different* valid noise field, not upstream's. The keyed and
  unkeyed arms are therefore not sample-for-sample comparable; only their
  statistics are.
* Nothing here tests whether a fix *generalises*. Every phospho structure in this
  benchmark is in TRAIN (`RESULT_the_finetune_was_never_evaluable.md`).
