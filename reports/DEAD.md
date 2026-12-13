# DEAD — do not re-derive, do not re-quote

Split out of `STATUS.md` 2026-12-12 to keep that file inside its 120-line cap.
Every line here is a claim that was tested and failed, or was published and
retracted. **Check this before re-running anything that looks promising.**
Nothing was removed in the move.

- **Single-sequence Protenix** cannot fold MHC-I (α1/α2 15–18 Å): inject MSAs.
- **Protenix restraints on the *default* ckpt** (real vs sham agree to 0.01–0.27 Å
  with demands 4 Å apart). `RESULT_protenix_constraint_dead.md`
- **The basin sweep** — init noise ≥4.81 Å swamps a ~6.8 Å effect; rebuild on σ.
- **"Chemically perfect phosphate"**; **"3× variance"**; **typing as a POSITION
  fix**; **charge for Glu63** (ASP→ASN +0.24 vs GLU→GLN −1.14: signs disagree).
- **RETRACTED earlier**: "two dihedrals" (χ2 through a 4 Å non-bond);
  "triangulation works" (named NH2–O2P, crystal 5.045 Å); "P4 prior reversion"
  (referent = the background).
- **RETRACTED 12-12, four**: (a) "P6-P moves the P4 phosphate 3.42 Å" — 7CIS is
  di-phospho like 7DYN yet P–NH1 is 6.187 (7DYN 3.334, 7CIR 6.753); one record
  per cell, the only predictor is *being 7DYN*. **Stands: the NH1 contact is a
  singleton, 1 of 3.** (b) "independently reproduced Zhao et al." — the notes
  were the thing under test; paper unread (paywalled). (c) "Glu63 carries the
  restraint's information" — rested on the cross-seed artifact; within s202
  Glu163 moves most (−2.41) and alone ends right (0.26). Non-identifiable.
  (d) "7/10 engage the demand" — clean at s202, absent at s303. Lived 20 min.
- **TRAPS:** check **R** before any circular mean (my own rule, broken); a
  referent equal to the background explains nothing — use an **empirical** null,
  never uniform; a scorer that **mins over an atom set** cannot verify a
  one-atom restraint (reported "2.70" for a 5.045 Å pair).

## The chi1 restraint route is IMPOSSIBLE in this channel (2026-12-12)

`g63_chi1`, `g63_chi1_sham`, `g63_chi1_prior` and `g63_stack6_chi1` are dead,
not merely unhelpful. Protenix's constraint featurizer **refuses intra-chain
contact pairs outright**:

```
constraint_featurizer.py:80  _canonicalize_contact_format
ValueError: A contact pair can not be specified on the same chain
```

Jobs 3673712/3673713 and the `_chi1` members of 3673747/3673748 reported
**COMPLETED** and produced **zero** structures — the error is caught per-sample
and logged, and the job exits 0. Every arm carrying the intra-peptide
`pep4 N — pep4 OG` pair produced 0 cif files; `g63_stack6` and
`g63_stack6_sham` in the same jobs produced 10 each.

So the `intra=True` feature I added to `build_restraint_input.py` builds JSON
that the inference path cannot consume. The chi1 hypothesis is untested, **not
refuted**, and testing it needs a different mechanism than this channel — the
restraint API can only express receptor–peptide demands.

The pre-registered chi1 prediction (that a chi1 demand should help `free` and
conflict with `v2`) therefore remains open.
