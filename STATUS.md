# STATUS — 2026-12-13

**Deadline: Tuesday 2026-12-23 (confirmed with Ernest). Nothing has been sent to
Ernest or Dima.**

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

## Current work: the fix
Paired differential supervision — a loss on the between-state difference alongside
absolute accuracy. **Not submitted; the queue is empty.**
* `patches/differential_loss.py` — being rewritten to supervise signed changes in
  peptide–groove Cα distances instead of Cartesian displacement (rotation
  invariant, removes a whole defect class).
* `scripts/build_pair_correspondence.py` — **has 4 blocking defects, do not run.**
  See `reports/AUDIT_correspondence_defects.md`.
* Paired batching and training-step wiring: not written.
* `BoltzCropper` order-preservation on the training path: **unverified, and it
  gates correctness.**

Gate, per Saif: a one-family overfit recovering both 7CIQ and 7DYN at ordinary
inference, then leave-one-family-out comparing ordinary fine-tuning against
differential supervision at identical budgets.

## Data
21 records, 8 scorable families, 10 samples each — `runs/eval_val99/pb_off` on
LS6 (job 3674992, complete). **We hold 11 of the 22 phosphopeptide MHC-I entries
in the PDB**; the 11 missing include 7cis (a 4th member of RRFSRSPIRR), 7s8e (a
5th of EPRSPSHSM) and 3fqr. 14-3-3 (654) and SH2 (200) are larger but bind
phosphopeptides *because* of the phosphate, so unmodified counterparts are
expected to be rare — count cross-state families before assuming they help.

## Known-unresolved
3fqn/3fqr returns 23.4 Å while the receptor fits to 0.106 Å; cause never found,
excluded by a stated >10 Å rule. 4NNY/4NNX is the only pair that works on every
metric and is **still unreplicated at a second seed**.
