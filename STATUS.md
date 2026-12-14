# STATUS — read this first, before any work   (2026-12-13)

**Rules.** Hard cap **120 lines** — if an edit would exceed it, delete or split
something. State only; each line points at its report. `reports/INDEX.md` indexes
all 75. Archives: `reports/DEAD.md`, `reports/TRAPS.md`.

**Deadline: Tuesday 2026-12-23 (Saif confirmed with Ernest).** NOTE: the previous
STATUS said "presentation Mon 15 Dec, freeze Sun 20:00" — if a 15 Dec slot is
still live this is wrong and everything below re-prioritises. Nothing has been
sent to Ernest or Dima.

## THE GOAL — this, not the phospho work
Median peptide Cα RMSD **≤ 0.66 Å**, **< 5 records above 2.0 Å** (MHC-Fine's
published median on *their* set — to beat, not like-for-like). **Now: 0.728
held-out 69, 0.744 all 99. NOT MET.** See `GOAL.md`. Modified-residue behaviour
is secondary and justified only if it moves the RMSD or is a defect-with-a-fix.
Everything below is that secondary track.

## The result
**Boltz commits to a single real conformer per peptide family and emits it for
every chemical state.** For 12 of 15 same-family state pairs the predicted
ensembles are statistically indistinguishable: mean pairwise RMSD *between* two
states' samples is no larger than *within* one state's, and the ensemble means sit
within their own sampling error. For 7CIQ/7DYN, `between` (0.926 Å) is **below**
`within` (0.939 Å) while the crystals differ by 2.314 Å. It is not an average of
the conformers — in the three families spanning >1.5 Å, 5 of 7 records sit closest
to a *real* crystal. Not a phospho bias either: the dominant conformer is the
unmodified pose in one family, phosphorylated in two, doubly phosphorylated in
another.

Read `reports/RESULT_states_indistinguishable.md`, then
`RESULT_family_pose_collapse.md`, then `RESULT_oracle_controlled.md`.

## What is withdrawn
`reports/RETRACTION_selection_not_ruled_out.md` — selection is **not** ruled out;
the target conformers are **not** absent; "only training remains" was unsupported.
`RESULT_phosphorylation_breaks_the_backbone.md` is retracted in place: it pooled
four conditions, and the cause was a known leaving-atom bug with an existing patch
(85% → 10% defective with `BOLTZ_DROP_LEAVING_ATOMS=1`, which **defaults off**).
Treat any older report as superseded unless it is listed above.

## RESULT 2026-12-13: parent typing FAILS (job 3675845)
Typing a modified residue's per-atom tokens as its parent raises the bond-violation
rate at that residue **33.3% -> 70.0%** (intact samples 554 -> 364 of 1050) -- and
typing them as the WRONG residue (TRP, `sham`) does the same (65.9%, 365). So
chemical identity is not what damages geometry; labelling ten atom tokens of one
residue with a standard type is. Conformationally `parent` does not beat `off` on
either post-cutoff pair, controls move more, specificity 1.90x -> 1.73x. Two
pre-registered failure conditions fired. Do not pursue `atom_parent_typing` as
designed. Next: a one-token-per-residue `anchor` arm, and the unexplained 30%-vs-5%
defect that exists with nothing patched.
`reports/RESULT_parent_typing_fails_and_sham_explains_why.md`

## READ FIRST: chemical validity gates everything  (2026-12-13)
**`runs/eval_val99/pb_off` — the arm every conformational claim here rests on —
is 115/210 samples chemically intact.** The validity gate only ever read `.pdb`
(the `predict` path); the eval path writes `coords.npz` with no atom names, so
**every arm this project has run was ungateable until now**.
`scripts/check_chem_validity.py --dumps <arm>` closes that.

The defect is **local to the modification**: peptide bonds touching a modified
residue are outside the 1.20–1.45 Å window **30.0%** of the time vs **5.1%** for
bonds in the *same* records and 3.5% in unmodified records; paired by record
**11/11 worse, 0 better, p = 0.0010** (the floor for n=11). Replicated
independently in the EPR arms (7/8, p = 0.0156). It is **not** the leaving-atom
bug (that acts in `parse/schema.py`, which the eval path never calls) and not the
token-collapse bug. `reports/RESULT_the_defect_is_at_the_modified_bond.md`.

**Consequences, both load-bearing:**
* **7ciq/7dyn has 0 of 10 chemically valid sample pairs — it cannot be scored at
  all.** Every statement about 7DYN's state contrast, the 0.4%-recovery baseline
  included, came from structures that are not molecules at the site in question.
  It is doubly phosphorylated, so it has the worst odds of a clean draw: the
  headline system is where covalent geometry fails most.
* **4nny/4nnx survives the gate unchanged** (0.852 vs 0.872; 50.2% recovered;
  3/3). The one pair that works is not an artifact of broken geometry.
* **10 samples cannot support this analysis.** ~30% of sample *pairs* survive, so
  counts of 2–4 force every sign test to p ≥ 0.25 *by construction*. Use
  `scripts/ls6_keyed_s50.slurm` (50 samples, ~15 valid pairs) for anything
  scientific. Always report `--chem-gate` and ungated tables together.

## READ SECOND: the benchmark pools recall and generalisation  (2026-12-13)
Boltz-1 trains on everything released **before 2021-09-30**. RCSB dates put
**12 of the 21 records inside that window**, and the split falls exactly along
peptide family: 3FQ (2009), 4NN/4NO (2014), 5IE (2016) are **training data**;
7CI/7DYN (2022-03-09) and 7RZ/7S7/7S8 (2022-11-02) are **post-cutoff**.

**The one pair that recovers its displacement, 4nny/4nnx at 50.2%, is a training
pair — and both families reported as collapsing worst, EPRSPSHSM and RRFSRSPIRR,
are entirely post-cutoff.** Necessary but not sufficient, which is the careful
version: 4no0/4no2 is a training pair with the benchmark's largest crystal
difference (2.54 Å) recovering 3.1%, and 3fqt/3fqu is a training pair at −8.8%.
So not simply memorisation — but no post-cutoff pair shows state-dependence, and
on current evidence the two accounts cannot be separated.

**No recovery number may be quoted without the train/post label**
(`seen_in_training()` prints it in every row). A fix evaluated mainly on
pre-cutoff records measures recall; the honest test set is the 9 post-cutoff
records. `reports/RESULT_the_benchmark_pools_recall_and_generalisation.md`.

## Current work: matched-noise state contrast  (2026-12-13)
**The confound every paired measurement here has carried is now removed.**
Upstream draws diffusion noise by POSITION in the RNG stream, so a phospho record
(4 extra atoms) and its unmodified partner never shared noise even at one
`BOLTZ_SEED` — `RETRACTION_selection_not_ruled_out.md` §4 recorded this and
nothing was done. `src/keyed_noise.py` keys noise on **atom identity**, so sample
k of both members gets bit-identical noise on every shared atom and `d_pred[k]`
becomes the causal effect of the phosphate at fixed noise, null zero by
construction. 7 properties + 6 required-to-be-caught mutants in
`tests/test_keyed_noise.py`; fifth declared `boltz-src` patch state, inert when
`BOLTZ_KEYED_NOISE` is unset. Read `reports/RESULT_keyed_noise_instrument.md`.

* **`scripts/check_pair_coupling.py` — run it before any paired experiment.** It
  found keys coupling 7rzd/7rzj at only 0.729 because deposits interleave
  different numbers of discarded water/ion chains, shifting `asym_id` and
  `res_idx`; 7ciq/7dyn coupled at 1.000 only by luck. Keys now use chain ordinal
  among KEPT chains + residue index from that chain's start. **10 of 11 pairs now
  couple at ≥0.999 and the unshared atoms are exactly the phosphates.**
  **4no5/4no3 does NOT couple (0.913) and is excluded; cause unknown.**
* **Queued:** 3675730 (fast, 6 records: target + null control + the working pair,
  dev queue) and 3675718 (full 21 records, 3 arms, gpu-a100, ~17:10).
  Both carry inertness + determinism + gate-is-live checks.
* `scripts/score_state_contrast.py` — signed projection, never a cosine. On the
  existing unkeyed arm it independently reproduces `RESULT_the_benchmark.md`'s
  `d_xtal` column. **Baseline: 7ciq/7dyn recovers 0.4% of the 2.314 Å
  displacement (6/10, p=0.75); 4nny/4nnx recovers 51% (10/10, p=0.0020) and is
  still the only case that works.** Specificity 1.84× (responsive vs control).
* **A control of mine was withdrawn for being unfirable**: the `decoupled` column
  equals the coupled mean by algebra, both being `<mean(B)−mean(A),u>`. Coupling
  changes the DISPERSION and the validity of the paired sign test, never the
  estimate. Caught by running the scorer on existing data first.

## Parked: paired differential supervision
Still the only route that *creates* a sensitivity, and still blocked.
* `scripts/build_pair_correspondence.py` — **4 blocking defects, do not run**
  (`reports/AUDIT_correspondence_defects.md`). Note its B1 is dissolved rather
  than fixed by keyed noise's canonical keys.
* Paired batching and training-step wiring: not written. `BoltzCropper`
  order-preservation on the training path: **unverified, and it gates correctness.**
* Gate, per Saif: a one-family overfit recovering both 7CIQ and 7DYN at ordinary
  inference, then leave-one-family-out against ordinary fine-tuning at equal budget.
* Reminder that outranks the design: **every phospho structure is in TRAIN**, so a
  training fix is hard to make interpretable here. A guidance/inference fix is not
  subject to that objection, which is the main argument for doing it first.

## Data
21 records, 8 scorable families, 10 samples each — `runs/eval_val99/pb_off` on
LS6 (job 3674992, complete). **We hold 11 of the 22 phosphopeptide MHC-I entries
in the PDB**; the 11 missing include 7cis (a 4th member of RRFSRSPIRR), 7s8e (a
5th of EPRSPSHSM) and 3fqr. 14-3-3 (654) and SH2 (200) are larger but bind
phosphopeptides *because* of the phosphate, so unmodified counterparts are
expected to be rare — count cross-state families before assuming they help.

## TRAPS — read before configuring a run or quoting a number
**`reports/TRAPS.md`**, 20+ entries, each a run already paid for. The four that
bite most: grep the reports first (`USE_MSA=false` is fatal); "COMPLETED" does not
mean it did the work; compare within one seed and read the condition from the
output PATH, not the directory you pointed at; one table, one script.

## Known-unresolved
3fqn/3fqr returns 23.4 Å while the receptor fits to 0.106 Å; cause never found,
excluded by a stated >10 Å rule. 4NNY/4NNX is the only pair that works on every
metric and is **still unreplicated at a second seed**.
