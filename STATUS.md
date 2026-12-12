# STATUS — read this first, before any work

**Rules.** Hard cap **120 lines** — if an edit would exceed it, delete something.
State only: no evidence, no derivations; each line points at its report.
`reports/INDEX.md` indexes all 74. Update in the commit that changes the thing.
Last updated **2026-12-11**, after measuring pose error in Å reversed a claim.

---

## THE GOAL

Median peptide Cα RMSD **≤ 0.66 Å** on our validation split with **< 5 records
above 2.0 Å** (MHC-Fine's published median, on their test set, so a target to
beat rather than a like-for-like). `GOAL.md`

**Now: 0.728 Å held-out 69, 0.744 Å all 99. Not met.**

Secondary: explain and fix what the model does with modified residues. `GOAL.md`
says *do not let mechanism work become the project* — it needs a reason if it
moves neither the RMSD nor a defect-with-a-fix.

---

## LIVE — claims that currently stand

- **THE P4 DEFECT IS ONE INTERACTION.** Boltz-1 forms the Arg62 salt bridge in
  20/20 samples (3.09±0.41 Å vs crystal 2.70), then swings the phosphate away
  from **Glu63**: **8.17±0.35 Å** vs crystal **4.47**, **0/20** closer. sd 0.35 ⇒
  deterministic, and essentially the whole 2.5 Å P4 error. Mechanism (charge vs
  side-chain length) **confounded**; isosteric test running.
  `RESULT_p4_glu63_refusal.md`
- **P4 and P6 are different problems.** P4 2.20–2.91 Å (tight ⇒ systematic,
  best-of-N cannot fix it). P6 0.28–4.64 Å ⇒ sampling hits it: **1 in 20 reaches
  0.28 Å at peptide Cα 0.532 Å, inside the 0.66 Å target** — the pose *is*
  generated. But P6 is unanchored and crystal-flagged (B/meanB 2.71): soft target.
- **Best config for the pose is `prune`** (2.56 / 2.00 Å) over `off` (3.05/3.24)
  and our `treatment` (5.22/7.03).
- **Confidence cannot rank poses.** The whole 0.28–4.64 Å spread sits inside
  pLDDT 0.007; ρ=−0.32, n=20, p≈0.17. Best-of-20 by confidence gives 1.66 Å
  where the true best is 0.28 Å.
- **Parent typing fixes peptide-bond geometry.** 22/60 → 1/60, sham arm, and the
  wrong parent costs 24/60 clashes. `RESULT_typing_four_arms.md`
- **EPR ladder (typing OFF).** Seven crystals, one identical HLA heavy chain, one
  scaffold, chemistry varying only at P4. **6/6 predictions too exposed** — a
  one-directional bias, the robust claim. Determinism 0.009 Å RMSD between
  sequence-identical records; 7RZJ's outlier was **batch composition**, now
  explained. Magnitude figures **void** (self-occlusion); SASA leg un-audited.
  `RESULT_epr_ladder_p4.md`
- **Single-sequence Protenix cannot fold MHC-I** (α1/α2 fit 15–18 Å). Always
  inject real MSAs. `RESULT_protenix_msafree_fails.md`

## DEAD — do not re-derive, do not re-quote

- **VOID (3rd time): the Protenix restraint result.** The **contact embedder was
  never enabled** — `configs_base.py:290` defaults it off, `embedders.py:413`
  returns `z_constraint = None`, and the runs used
  `protenix_base_default_v1.0.0`; only `protenix_base_constraint_v0.5.0` turns it
  on. The md5 real-vs-sham argument was **circular**. Redo needs that checkpoint
  plus a control that *must* deform the output.
- **VOID as stated: the basin sweep.** At f ≤ 0.7 init noise is **≥ 4.81 Å** vs
  a ~6.8 Å effect; churn active; the pure-noise arm is *closest* to truth; the
  one informative arm (f=0.9) is corrupt. Rebuild on **σ, not f**, with an
  **RMSD** observable. f=0.0 is **not** upstream — use `BOLTZ_INIT_COORDS` unset.
- **"Chemically perfect phosphate."** Empty (every residue group is near-ideal)
  and **false**: vs the CCD ideal, ester bonds are contracted (1.548 vs 1.609)
  and the asymmetry collapses 0.129 → 0.023 Å. `RESULT_rigid_group_test.md`
- **The "3× phosphate internal variance" ratio.** Confounded; matched in-chain
  it is ~1.6×/2.5× and evidences nothing.
- **Typing as a POSITION fix.** It improves burial while more than doubling the
  phosphate placement error (P6 3.24→7.03 Å). `RESULT_typing_position.md` carries
  the superseded banner.
- Also dead: **`p=8.7e-06` / "28% of magnitude" / "Spearman 1.000"** (never
  existed; ρ=1.000 on n=3 has p=0.33); **7CIS as evidence** (groove register
  shifted +1 — sequence is *not* shifted, so say groove-slot); **"EPR receptor
  chains differ"** (byte-identical in all seven); **our 7DYN P-atom error of
  2.3–3.2 Å as novel** (it sits at Soultana's published 2.0 Å threshold).

## RUNNING

- 3671166 isosteric charge control (ASN/ASP, GLN/GLU at P4). 3671167 `prune` ×200.
  3671190 Glu63 single-distance restraint on `protenix_base_constraint_v0.5.0`
  with a **forcing positive control** (phosphate→Glu53, 21 Å in crystal, demanded
  at 2–3 Å). Nothing sent to Ernest or Dima.

## NEXT, in order — presentation **Mon 15 Dec**, freeze Sun 20:00

1. Read out 3671166 / 3671167 / 3671190. The restraint arm is the "by any means"
   answer: if the model fights a single satisfiable distance, conditioning fails
   too.
2. **Boltz-1's own steering potentials** — `fk_steering` / `guidance_update` are
   `false` in every config we have run.
3. **Audit the pose numbers.** Nobody but me has computed them.
4. Rescore the EPR ladder batch-free on a matched convention; magnitude void.
5. Fix the contact census (91/108/10 are pairs → unique 52/67/6, "6×" → 4.1×),
   the B-factor atom set (2.71 is side-chain), and two self-contradicting reports.
6. Reconcile LS6 with origin (**50 behind**); `diffusion.py` docstring; guard
   basin truncation when steering is on.

## TRAPS — each has already cost a run

- **Grep the reports before quoting a number or choosing a config.** n=5
  underpowered, `USE_MSA=false` fatal, best-of-100 done — all three repeated.
- **A flat negative means check the index.** EPR's modification is at P4, not 6.
  Index PTM scaffolds by `seqid`, never by position in a filtered list — an
  `is_amino_acid` filter drops E7P/OSE and shifts everything by one.
- **"COMPLETED" ≠ did the work.** A 1-second job printed *"already done,
  skipping"*. Verify outputs, not exit states.
- **A channel that changes the output is not one that works.** Different outputs
  from different inputs is circular — demand a control that *must* deform the
  output, plus same-input-twice. Check the feature is **enabled**, not parsed.
- **Patches are env-gated, default off, and some act only at parse time.**
- **Cite line numbers you just read.** Four reports cited `pser_sasa.py:152`, a
  `sys.exit`, for months; the reference is line 182.
- **Two burial conventions exist.** 0.109 is the one to quote for a single
  record (`RESULT_sasa.md`), but never for a cross-chemistry contrast — the
  phosphate occludes its own OG, which inflated an EPR effect by ~74%.
- **Burial is a projection; measure distance.** Typing "improved position" by
  burial while moving the phosphate 3.8 Å further away.
- **Evaluate a pre-registered check on a DIFFERENT observable** than its claim.
- **Don't fight the patch-state guard** — declare a new named state.
