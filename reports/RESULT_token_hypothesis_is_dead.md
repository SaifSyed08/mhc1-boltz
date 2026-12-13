> **OVERCLAIMED — corrected 2026-12-13 after Saif's objection.** The title and
> several statements below say "refuted" and "dead". **That is absence of
> evidence read as evidence of absence.** With n = 7, the 95% CI on
> `treatment − sham` is **[−0.085, +0.032] Å** (mean −0.027, sd 0.063, t₆):
> non-significant, and **not an equivalence result**.
>
> Worse, and this is the substantive problem: **every one of the 30 metric fields
> in those runs is backbone** — `ca_rmsd`, `groove_rmsd`, `pep_rmsd*`,
> `pep_internal*`, `lddt_*` — and the runs dumped **no coordinates**. The
> phosphate sits ~4 bonds out from Cα. So the typed arms measured a quantity
> nearly **blind to phosphate placement**, which is where the 2.359 Å error
> actually lives.
>
> **What the evidence supports:** parent typing does not move peptide backbone
> accuracy, bounded at ±0.09 Å. **What it does not support:** any statement about
> the broader representation hypothesis, which remains **untested** because no run
> that varied representation ever scored a side-chain atom. Read the title as
> *"parent typing is not the fix"*, not as *"representation does not matter"*.

# The token hypothesis is refuted, and it was refuted on Dec 11 — my "never tested" retraction was itself false

2026-12-13. Saif asked: *"Parent typing never properly evaluated? I thought we
tried it a gazillion times."* He was right. This corrects commit `d225156`
("Retract 'root cause': the token hypothesis was never tested"), which made a
false claim while purporting to be a retraction.

## What already existed

`runs/eval_val99/typed_off/`, `typed_treatment/` and `typed_sham/`, written
**2026-12-11 04:42**, three arms × **99 records** each, scored on the eval path
by `scripts/typing_accuracy_arms.py` — a comparator written the same morning that
*asserts atom-count parity before reporting any cross-arm difference and refuses
the ones that fail.*

**`treatment − sham` is the only attributable contrast.** Both set
`is_standard=True`, so token counts, representative atoms and frames are
identical and **only the residue's identity differs**: SEP typed as its true
parent SER, against SEP typed as a deliberately wrong TRP.

| metric | median `trt − sham` | sign test |
|---|---:|---|
| `pep_internal_all` | **+0.0017 Å** | 3/7, p = 1.0000 |
| `ca_rmsd` | −0.0103 Å | 6/7, p = 0.1250 |
| `groove_rmsd` | −0.0028 Å | 5/7, p = 0.4531 |

**The correct parent identity buys nothing over a deliberately wrong one.**
0.002–0.01 Å. Per-record, `trt − sham` on `pep_internal_all` runs +0.043,
−0.074, −0.146, +0.003, −0.020, +0.002, +0.006 — noise with no sign preference.

`off − treatment` is +0.0107 Å (3/7, p = 1.0) on the scope-matched metric, and
is **not attributable** in any case: it bundles four simultaneous changes —
residue identity, tokenization granularity, the token's representative atom
(per-atom → CA), and the frame mask. Its per-record spread is also wild in the
wrong direction: 7dyn is **−0.658 Å**, i.e. typing made the flagship case
substantially *worse*, while five others sit near +0.1.

## The three things I got wrong last night

1. **"`retype_processed.py` has never been run, no typed dataset exists, the
   hypothesis has never been tested on the accuracy path."** False. Three
   eval-path arms with 99 records each predated that statement by two days. What
   was true — and what I mistook for the whole picture — is that the *datasets*
   in `data/processed_typed_*` were rebuilt today; the Dec 11 arms were scored
   from datasets since removed.
2. **"If `pb_treat` beats `pb_off` the token hypothesis has its first real
   support."** It was not the first test and there was no support to be had.
3. **The job IDs I reported (3674960, 3674961) never ran** — both
   `CANCELLED` at `00:00:00` elapsed. Their replacements (3674970/71/72) ran on
   **7 records** against the Dec 11 arms' 99, so they were strictly weaker, and
   3 of the 7 (`3fqu`, `4nnx`, `3fqx`) were throwing
   `remove_invalid_chains failed … KeyError` — the typing index shift — which
   would have reintroduced exactly the scope mismatch the comparator exists to
   refuse. **Cancelled.**

## The power ceiling, which was documented and which I ignored

From `typing_accuracy_arms.py`'s own header: validation holds **99 records, 7
phosphorylated**; test holds **71 records, 0 phosphorylated**; train holds 914,
11 phosphorylated. The test split cannot be used at all. **The signal lives in 7
paired records**, and an exact two-sided sign test gives p = 1.0 for 4-of-7,
0.45 for 5-of-7, 0.125 for 6-of-7 — **nothing short of 7-of-7 reaches p < 0.05.**

This was written down two days before I submitted three jobs to answer a question
it had already answered, under a design it already showed could not reach
significance.

## What this kills

- **"Boltz has no token for a phosphate" as a cause of conformational error.**
  Dead on a matched-scope, matched-tokenization contrast. The tokenization
  observation remains true and remains *background* — it was known upstream and
  in `patches/parent_typing.py` (dated Dec 10) before I called it a discovery.
- **The "one-line fix".** Already dead for an independent reason: the
  non-standard branch hard-codes `res_type=unk_id`, so `type_only` cannot work.

## What survives

Nothing here touches the backbone/side-chain results in
`RESULT_the_metric_artifact.md`, `RESULT_phosphosites_not_special.md` or the
spread/slope/bias sections of `RESULT_p4_is_a_position_problem.md`. Those are
frame-free dihedral and distal-atom measurements on 58–129 ordinary structures
and do not depend on tokenization at all.

## The trap

**Before running an experiment, grep the repo for its own result.** The arms, the
comparator, the scope-mismatch guard and the power calculation all existed. I
wrote a retraction asserting the test had never been run without checking
`runs/eval_val99/` for the directory names the script names in its docstring. A
retraction that introduces a new false claim is worse than the claim it retracts.

## The second trap

**A phospho-record count is the power ceiling, not the record count.** Every
future experiment on this hypothesis is bounded by 7 paired validation records
until the split changes. Quote that ceiling in the submission, not after.
