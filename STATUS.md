# STATUS — read this first, before any work

**Rules.** Hard cap **120 lines** — if an edit would exceed it, delete something.
State only: no evidence, no derivations; each line points at its report.
`reports/INDEX.md` indexes all 74. Update in the commit that changes the thing.

Last updated 2026-12-11, after an independent audit voided two results.

---

## THE GOAL

Median peptide Cα RMSD **≤ 0.66 Å** on our validation split with **< 5 records
above 2.0 Å** (MHC-Fine's published median, on their test set, so a target to
beat rather than a like-for-like). `GOAL.md`

**Now: 0.728 Å held-out 69, 0.744 Å all 99. Not met.**

Secondary goal the work has drifted toward: explain and fix what the model does
with modified residues. `GOAL.md` says *do not let mechanism work become the
project* — so such work needs a reason if it moves neither the RMSD nor a
defect-with-a-fix.

---

## LIVE — claims that currently stand

- **Parent typing fixes peptide-bond geometry.** Broken bonds 22/60 → 1/60, with
  a sham arm and a safety condition (the wrong parent costs 24/60 clashes). Our
  strongest controlled result. `RESULT_typing_four_arms.md`
- **EPR ladder (typing OFF).** Seven crystals, one byte-identical HLA heavy
  chain, one 9-mer scaffold, chemistry varying only at P4. Crystals bury P4 by
  **+0.44** on phosphorylation; Boltz-1 gets the sign at **~59%** of the
  magnitude (7RZJ excluded) and is too exposed in every scorable record — a
  one-directional bias, not scatter. Determinism verified at **0.009 Å RMSD**
  between sequence-identical records, so the 0.059–0.102 crystal spread is a
  real floor and the 0.13–0.39 errors clear it. Audit-confirmed: no off-by-one,
  identities re-derived from mmCIFs by `seqid`. **Open:** 7RZJ predicts 0.97 Å
  from its sequence-identical partners, cause unknown, excluded pending
  explanation; and the **SASA leg is still un-audited**.
  `RESULT_epr_ladder_p4.md`
- **Parent typing moves POSITION too, not just bonds.** 7DYN P4 (crystal 0.528,
  well determined): error −0.072 `off` → **−0.015** `treatment`, a 79% cut, with
  the spread 2.5× tighter; ~5.6σ at n=20. `treatment`−`prune` = +0.049 isolates
  typing with the atom set fixed, so it is **not** scoped to our v1.0.0 pin.
  Wrong parent is worst. Zero GPU — the structures were already on disk.
  Caveat: the second site (P6) is flat, and its crystal value is flagged
  poorly determined (B/meanB 2.71). `RESULT_typing_position.md`
- **Single-sequence Protenix cannot fold MHC-I** (α1/α2 fit 15–18 Å). Always
  inject real MSAs. `RESULT_protenix_msafree_fails.md`
- **Burial figure to quote is 0.109, not 0.043.** `RESULT_sasa.md` adjudicates
  the two conventions.

## DEAD — do not re-derive, do not re-quote

- **VOID (3rd time): the Protenix restraint result.** The **contact embedder was
  never enabled** — `configs_base.py:290` defaults it off, `embedders.py:413`
  returns `z_constraint = None`, and the runs used
  `protenix_base_default_v1.0.0`; only `protenix_base_constraint_v0.5.0` turns it
  on. The md5 real-vs-sham argument was **circular**. Redo needs that checkpoint
  plus a control that *must* deform the output.
- **VOID as stated: the basin sweep.** At f ≤ 0.7 initialisation noise is
  **≥ 4.81 Å**, larger than the ~6.8 Å effect sought; churn active throughout;
  the pure-noise arm is *closest* to truth; the one informative arm (f=0.9,
  σ=0.113 Å) is the corrupt one. Burial cannot grade 7DYN, whose crystal value
  (0.109) ≈ the model's unconditional answer (0.158). Rebuild on **σ, not f**,
  with an **RMSD** observable. f=0.0 is **not** upstream — the bit-exact control
  is `BOLTZ_INIT_COORDS` unset.
- **"Chemically perfect phosphate."** Retracted as empty (every residue group
  has near-ideal mean internal geometry) and additionally **false**: against the
  CCD ideal the ester bonds are systematically contracted (1.548 vs 1.609) and
  the ester-vs-terminal asymmetry collapses 0.129 → 0.023 Å.
  `RESULT_rigid_group_test.md`
- **The "3× phosphate internal variance" ratio.** Confounded; matched in-chain
  it is ~1.6×/2.5× and evidences nothing.
- Also dead: **`p=8.7e-06` / "28% of magnitude" / "Spearman 1.000"** (never
  existed; ρ=1.000 on n=3 has p=0.33); **7CIS as evidence** (groove register
  shifted +1 — sequence is *not* shifted, so say groove-slot); **"EPR receptor
  chains differ"** (byte-identical in all seven); **our 7DYN P-atom error of
  2.3–3.2 Å as novel** (it sits at Soultana's published 2.0 Å threshold).

## RUNNING

- LS6 queue **empty**. Organizer agent writing `reports/INDEX.md` and
  `reports/INDEX_CONFLICTS.md`. Nothing has been sent to Ernest or Dima.

## NEXT, in order

1. **Score the other 8 sequences** in the typing arms (zero GPU); `asp4`/`glu4`
   carry no phosphate and are a free specificity check. Then audit it.
2. **7RZJ**: solo runs 3671123/4/5 in flight. MSA and `connections` are both
   eliminated; batch composition is the last hypothesis. Also confirm P4's six
   atoms are resolved in all six records (masks differ 10/17/17/8/4).
3. **Audit the SASA leg** of the EPR ladder — the one part still unchecked.
4. Reconcile `RESULT_epr_p6_samestate.md` and `RESULT_p6_per_deposit.md:71-76`,
   which contradict their own corrected numbers; fix the contact census
   (pair-counts 91/108/10 → unique atoms 52/67/6, so "6×" → **4.1×**) and the
   B-factor atom set (2.71 is side-chain, not all-SEP).
4. **Parent typing on the EPR ladder, four arms** (`off`/`treatment`/`sham`→TRP/
   `prune`) via the YAML path; typing acts at parse time only and cannot be
   tested on the eval path. E7P and OSE are free untreated controls.
5. Relaunch restraints on the constraint checkpoint; rebuild basin on σ.
6. Reconcile LS6 with origin (**50 commits behind**); fix the `diffusion.py`
   docstring; add a guard refusing basin truncation when steering is on.

## TRAPS — each has already cost a run

- **Grep the reports before quoting a number or choosing a config.** n=5
  underpowered, `USE_MSA=false` fatal, best-of-100 already done — all three
  repeated anyway in one day.
- **A flat negative means check the index.** EPR's modification is at P4;
  position 6 is SER throughout, so the default returns a convincing null. Index
  PTM scaffolds by `seqid`, never by position in a filtered list — an
  `is_amino_acid` filter silently drops E7P/OSE and shifts everything by one.
- **"COMPLETED" ≠ did the work.** A 1-second job printed *"already done,
  skipping"*. Verify outputs, not exit states.
- **A channel that changes the output is not a channel that works.** Different
  outputs from different inputs is circular. Demand a positive control that must
  deform the output, and a same-input-twice control. Check the feature is
  **enabled**, not merely parsed.
- **Patches are env-gated and default off** (`BOLTZ_PARENT_TYPING`), and some
  act only at parse time.
- **Cite line numbers you have just read.** Four reports cited
  `pser_sasa.py:152`, a `sys.exit`, for months; the reference is line 182.
- **Don't fight the patch-state guard** — declare a new named state.
