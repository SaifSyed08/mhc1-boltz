# Recovery and continuation plan

Written 2026-12-07 on the backup Mac after the primary machine (Windows) went in for
repair with two unpushed commits and a seven-file staged set on it. Those are gone.
This plan says what was lost, what is rebuilt from where, and what order the science
continues in.

## Ground rules carried over

- Nothing Ernest- or Dima-facing ships without a claim-by-claim audit, plus an
  interpretation/methods pass and an adversarial pass against every headline.
- Verify a flagged claim at the cited line. Auditors produce false positives too.
- Default to the weaker, better-supported claim. State the superposition frame with
  every RMSD. Flag a methodological problem rather than quietly fixing it.
- Never compute on a crystal and describe the result as a property of a prediction.
  This is the specific error that cost claim C on 2026-12-07.

## What was lost, and the recovery source

| Lost | Source | Phase |
|---|---|---|
| `src/peptide_rmsd.py` scoring fix + `ca_by_name` containment guard | **on LS6** — was synced directly | 2 |
| `scripts/pocket_magnitude.py` + round6 section 5a | rewrite; `val_state*.json` are in the repo | 1 |
| `pser_sasa.py` (with `--probe`, `--no-b2m`) | rewrite; crystals re-fetched from RCSB | 1 |
| `modres_scoring.py` | rewrite | 1 |
| `which_ckpt_dumped.py` | rewrite; needs the LS6 dumps | 2 |
| `which_conformer.py` CONFORMER_COORDS + spread block | rewrite on the repo's base version | 2 |
| RESULT_triage sections 8-correction, 9, 10; round6 5a, 6-correction | numbers are in the session log | 3 |
| `email_ernest_6.md` | final audited text printed verbatim in the session log | 4 |
| The deck | live artifact `206a176b`, intact | 4 |

Nothing computed on LS6 is lost. The repo is intact through `2c1c6c7` (104 commits).
What is gone is the source of five analysis scripts whose outputs are written down.

**Rewriting them blind is an independent reproduction.** The 1.08/0.40 spread and the
f = 0.54 sample were computed once, by one agent, and the auditor could not check them
for want of numpy. A blind rewrite that lands on the same figures retires that caveat.
One that does not is a finding. Either way the project is better off than if the
machine had not died, so long as the rewrite does not peek first.

## Phase 0 — local setup. DONE, no cluster needed

- `~/work/mhc1-boltz`, cloned, HEAD `2c1c6c7`.
- `.venv` with numpy 2.0.2, freesasa, gemmi 0.7.5, scipy 1.13.1.
- `~/work/structures/` — 7CIQ, 7CIR, 7DYN, 7CIS mmCIF from RCSB.
- `gh` 2.106.1 at `~/.local/bin/gh`.
- `~/.ssh/config` with a shared LS6 connection, `ControlPersist 8h`.

## Phase 1 — local rebuilds, no cluster needed

Order is by what Ernest is waiting on.

1. **`pser_sasa.py`.** Solvent accessibility of P6 across all four crystals, the one
   thing Ernest explicitly asked for that is still open. Blind target: the shared-atom
   column, which the log records as 0.94 to 0.11. Must report the shared-atom column,
   not all-atom: a phosphate adds ~150 A^2 and flatters the number. Must state that the
   denominator is conformation-dependent. `--probe` and `--no-b2m` exist because the
   auditor could not otherwise reproduce the figures.
2. ~~`pocket_magnitude.py`~~ **MOVED TO PHASE 2.** Not locally reproducible after all:
   `round6_pockets.py` reads the arm outputs from `runs/eval_pocket/*/*.jsonl`, and those
   live on LS6, not in the repo. The repo has only `per_record_mean.tsv` (pretrained vs
   one fine-tuned checkpoint). Blind targets when the data is in hand: 8 of 99 records
   moving more than 0.5 A for the oracle arm, 48 moving less than 0.1 A, paired mean
   -0.201 against median -0.031, and 7wj3 at 15.64 to 0.70.

2b. **Oracle reranker ceiling.** DONE, and it was locally checkable from
   `per_record_mean.tsv`. See `reports/RESULT_reranker_ceiling.md`. Reproduces the
   retraction exactly: 7CIR 1.98 to 1.82, oracle buys 0.16 A, family range 0.06 to
   0.50 A. Independently confirmed on two machines now.
3. **`modres_scoring.py`.** Peptide RMSD that includes modified residues, reported
   alongside the current metric so earlier runs stay comparable. This is a promise
   already made to Ernest in writing.

## Phase 2 — LS6. Needs one login from Saif, nothing more

`ssh ls6` once, with password and 2FA. The shared connection then covers 8 hours.

1. Recover `src/peptide_rmsd.py` from the cluster and commit it. Lost work recovered
   rather than rewritten.
2. Check job 3638260, queued before the machine went down: four checkpoints,
   query-only, closes the aggregate question.
3. Re-pull the coordinate dumps that lived at `~/mhc1-eval-pull/coords`. Pull them
   **per directory, not flattened** — flattening is what silently dropped the
   checkpoint attribution and caused the section 8 misattribution.
4. Rewrite `which_ckpt_dumped.py` and verify each dump's checkpoint by recomputing
   `pep_internal` and matching it to that job's own logged row, rather than trusting
   a docstring.
5. Rewrite the spread block and reproduce the 7CIR numbers blind.

## Phase 3 — the experiments that are actually worth compute

78,584 SU, expiring 2027-01-08, roughly one retrain. Spending it is a decision.

1. **SEP-to-SER swap.** Cheapest sharp test on the table. If the output does not move,
   the finding becomes "one default conformer, blind to the modification", which is
   better supported than the burial story that was retracted.
2. **Best-of-N, 50 to 100 samples** on 7CIQ/7CIR/7DYN, reporting minimum distance to
   each truth. This gates any reranker work: at three samples an oracle buys only
   0.16 A on 7CIR against the ~0.9 A needed to reach the basin, so "scoring not
   sampling" is currently unsupported. Do not commit to DeepRank before this returns.
3. **Accessibility on predicted coordinates.** Dumps are on disk. This is the one thing
   that makes the withdrawn claim testable rather than merely withdrawn.
4. Benchmark AF3 (Lonestar), Protenix, Mol-1 (Molence Bio, hosted via Tamarind, needs
   an account) on the four structures. Sample count fixed at 5 across all four, with
   wall-clock reported beside it, since matched sampling budgets are not automatic and
   getting that wrong cost rounds 1 to 4.

A retrain is not poster material unless it is the headline. 1, 2 and 3 are.

## Phase 4 — Ernest-facing, and the thing with no compute cost at all

1. **The walk-back note on "no idea".** Zero compute, highest leverage item in the
   whole plan. Ernest asked where Saif wanted to take the MHC work and got nothing,
   when the answer was TCR-pMHC toward neoantigen and vaccine design, with two measured
   results already pointing there: TCR-bound records 0.06 to 0.09 A worse over n=30 with
   no aggregate effect, and 8 of 9 predictions for VVVGADGVGK landing nearest 7ow4, the
   one entry without a TCR. Ernest's October "no TCR yet" was a sequencing instruction,
   not a prohibition. This is the item that turns Saif from the student who ran the
   experiments into the student with a direction, which is what a letter needs.
2. Reconstruct `email_ernest_6.md` from the session log, then re-audit it rather than
   trusting the reconstruction.
3. Deck: 15 slides is long for a group update. Slides 2 and 3 go first.

## Note on the goal

The deliverable that matters is a named, citable output with Dima's endorsement, on an
application clock rather than whenever the science finishes. The allocation expiring
2027-01-08 sits in the same window. That coupling is the reason Phase 3 is ordered by
cost and sharpness rather than by interest.
