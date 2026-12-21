# PRE-REGISTRATION: phosphate-group's own SASA burial as a cross-family selector

Written before computing. 2026-12-21.

## Prior-art check, done first, per instruction

Searched for every prior attempt at a phosphorylation-sensitive, oracle-free selection
signal before proposing this one:

- `basin_selector.py`'s six-feature panel (`RESULT_the_selector_fails_and_why.md`):
  `atypicality`, `chem_intact`, `clash`, `phos_partners` (contact COUNT near the phosphate),
  `phos_arg_any` (min distance to any Arg), `pep_strain` — all dead or contaminated. None of
  them is a SASA computation; `phos_partners`/`phos_arg_any` are binary/distance counts, not
  continuous occlusion, and both are hardcoded to peptide position 3 (0-indexed) — do not
  generalize across families.
- `RESULT_physics_recognition.md`: two "naive proxies" tested as crystal-recognition
  criteria — steric clash (dead, a generic diffusion-model artifact, not phospho-specific)
  and phosphate-to-basic-nitrogen CONTACT COUNTING (dead, chance-level rank-of-4, actively
  anti-correlated on 7CIS). Explicitly flagged as missing a desolvation term — **burial/SASA
  is exactly that missing term, and was never tried.**
- Tonight's P6 burial/depth work: scores a REMOTE, unmodified residue (P6) as a proxy for
  state, hardcoded to one family's numbering. Does not transfer to 3FQT/3FQU (register
  mismatch, P6 is PRO there) and weakens sharply on the second conditioning arm (7DYN).
- `RESULT_the_benchmark.md` already proposes, at the CROSS-COMPLEX level, that a phosphosite's
  solvent exposure predicts model error, using a **crude 4.5 Å contact count**, explicitly
  noting "a proper SASA would be better and is cheap to add" — **never done, and never done
  WITHIN one complex's own sampled ensemble** (that report's design is 11 complexes, ~1
  measurement each; this is 200 samples of one complex, a selector test, not a benchmark
  regression). This is the gap this pre-registration fills.
- `TRAPS.md` warnings respected: burial is a scalar projection and must be tested against the
  same RMSD-based Delta already audited tonight, never treated as a stand-in for position
  correctness on its own. The phosphate's own atoms (P, O1P/O2P/O3P) are the TARGET set here,
  excluded from the occluder set by construction (same mechanism `pred_sasa.py`'s `burial()`
  already uses correctly) — not the shared Ser/Sep backbone set, so there is no self-occlusion
  double-count of the kind that inflated an EPR effect by ~74% previously.

## The design

**Modified residues are located dynamically by residue name** (SEP present in the peptide),
never by a hardcoded position — the one change that makes this generalize across families
and avoids the register-mismatch failure that killed P6 on 3FQT/3FQU.

**Target atom set**: {P, O1P, O2P, O3P} only (falling back to OP1/OP2/OP3 naming if that is
what a given record uses — checked and printed, not assumed). Burial = 1 − SASA(phosphate
atoms, in complex) / SASA(phosphate atoms, peptide alone), identical Lee-Richards/probe/
radii convention as every burial computation tonight.

## Tests, fixed now, all reported together regardless of outcome

1. **RRFSRSPIRR, 7CIR-conditioned (200 samples, already on disk)**: the one modified residue
   is P4. Spearman(P4-phosphate burial, Delta).
2. **RRFSRSPIRR, 7DYN-conditioned (200 samples, already on disk)**: TWO modified residues,
   P4 and P6. Spearman for EACH against Delta_B (= BA−BB, already computed tonight).
   **Built-in control, predicted now**: P4 is the buried, state-INVARIANT site in 7DYN's own
   crystal (4 MHC contacts, backbone moves 0.23–0.30 Å by every reference) — predicted to
   show NO correlation. P6 is the exposed, state-RESPONSIVE site (0 contacts, 6.77 Å motion)
   — predicted to correlate, sign such that higher burial (less exposed than the model
   usually puts it) tracks toward whichever state's crystal has P6 more buried.
3. **RQASLSISV, 4NNX-conditioned (one 50-sample block, `capeval_..._keyed_3fqB`)**: locate
   the modified residue dynamically, test against Delta. Single block — reported as n=50,
   not inflated to look like the 200-sample tests.
4. **GLLGSPVRA, 3FQU-conditioned (same block, 50 samples)**: same test. This is the family
   that broke the P6-position convention earlier tonight (phospho at position 5, not 6) —
   dynamic location sidesteps that by construction, and this is the direct test of whether
   it actually does.

**Decision rule, Holm-corrected across all tests actually run (4, or 5 if 4NNY/3FQT — the
unmodified partners — also happen to carry a second site worth checking, checked and
reported if so, not silently dropped)**: |rho| > 0.3 at p < 0.05 counts as a real coupling,
exactly the bar used all night. A result is reported as a selector candidate only if it
clears this bar on the responsive-site tests AND the P4 (invariant-site) control stays null
— a positive P4 result unaccompanied by the predicted P6 contrast would indicate the feature
is tracking general sample quality, not phosphorylation state, and will be reported as such,
not as a win.

## Guard against overfitting, stated explicitly

All four tests are computed and reported in the same pass — no sequential reveal, no
stopping after the first family looks good. The P4/P6 internal control exists specifically so
a generic "good samples have less weird SASA everywhere" confound cannot pass as a state
signal. If 3FQT/3FQU's number depends on which of several plausible atom-naming conventions is
used, that will be stated, not silently resolved in favor of the convention that works.
