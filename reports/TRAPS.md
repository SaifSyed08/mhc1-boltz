# TRAPS — each of these has already cost a run

Split out of `STATUS.md` 2026-12-12 to keep that file inside its 120-line cap.
`STATUS.md` points here. **Read this before configuring a run or quoting a
number.** Nothing was removed in the move.

- **Use a position-matched null; never compare one structure to a CI on a
  population mean; check the varied feature has a nonzero weight.**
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
- **Two burial conventions exist.** 0.109 for a single record
  (`RESULT_sasa.md`), never for a cross-chemistry contrast — the phosphate
  occludes its own OG, inflating an EPR effect by ~74%.
- **Burial is a projection; measure distance.** Typing "improved position" by
  burial while moving the phosphate 3.8 Å further away.
- **Never pre-register a SCALE-FREE statistic and then buy n.** A cosine's null
  does not shrink with n; a projection's does. Per-position a cosine's null is
  0.95 and it is not a statistic at all.
- **Evaluate a pre-registered check on a DIFFERENT observable** than its claim.
- **Knowing a flag is set ≠ knowing what it disables.** `--no_potentials` was on
  every chem run; it is the *only* consumer of `rdkit_bounds_constraints`, which
  carry the OG–P ester bound. Upstream defaults it ON.
  `RESULT_potentials_were_off.md`. **TRACED: val99's 0.728 Å shares it** — never
  quote it beside MHC-Fine's 0.66 without saying steering was off.
- **Don't fight the patch-state guard** — declare a new named state.
- **A control must be satisfiable, not merely extreme** — a live channel may
  rightly ignore an impossible demand, and silence then means nothing. And
  **satisfying a restrained distance ≠ getting the position right** (2.14 Å of
  distance bought 0.42 Å of position).
- **Never swallow an exception around a scorer**, and **check a bond exists
  before quoting a torsion through it** — the two bugs that cost a retraction.
- **One table, one committed script that prints its own definition.** Two
  tables here could not be reproduced under any definition, because they mixed
  aggregations. A figure quoted beside a frame's name must come from that frame
  (published 0.27 for groove-180; that was the 275 frame, which fits 0.171).
- **Compare only within one seed, and read the seed from the output PATH** —
  the directory name does not carry it. Cost two retractions.

- **Protenix refuses INTRA-CHAIN contact constraints, and the job still exits 0.**
  `ValueError: A contact pair can not be specified on the same chain`. The error
  is caught per-sample and logged to stderr; sbatch reports COMPLETED. Two jobs
  looked fine and produced zero structures. **Count the output files before
  scoring, never trust the job state** — and note the per-arm asymmetry: in the
  same job, inter-chain arms wrote 10 cif each while the intra-chain arm wrote 0.
  (2026-12-12)
- **A constraint arm with no `N_msa` line in its log did not run.** The chi1 jobs
  had no `N_msa` and no `seed:` in stderr because inference aborted before the
  MSA was loaded. The standing "verify N_msa before scoring" check caught this
  one on its own. (2026-12-12)
- **FOUR of the six family deposits are 9-mers, and `chains_of` rejects them.**
  `score_restraint_v2.PEP_LEN = 10`, and `chains_of` raises on anything else, so
  7CIS, 7RZJ, 7S8A and 7S8E are refused outright. Only 7DYN and 7CIR are
  10-mers. Nine scripts import `chains_of`; those are safe only because each
  scores *predictions of 7DYN*. **Any family-wide analysis must use its own
  chain picker** (`8 <= n <= 12`) or it silently measures two deposits out of
  six while appearing to work. The phospho site is peptide position 4 in all
  six regardless, and 7DYN/7CIS carry a second at position 6. (2026-12-12)
