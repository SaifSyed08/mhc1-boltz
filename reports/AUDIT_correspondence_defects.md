# Audit of build_pair_correspondence.py: 4 blocking defects, 3 realized on local data

Recorded here because this audit is why the fine-tuning build was stopped, and
that record should not live only in a chat session. Findings by an independent
auditing agent, 2026-12-13, verified against `data/processed/structures/*.npz`
(53 records) and by running the script read-only in a sandbox.

**Verdict: do not run the fine-tune on the JSON this script emits.**

## B1 — `groove_ca()` has no resolved-atom filter
`score_phosbench.py:200` checks `self.resolved[a["CA"]]`; this script checks only
that the key exists. Unresolved atoms sit at exactly (0,0,0), verified across all
53 records. **17 of 53 records emit phantom origin atoms into `groove_frame`**
(7rtd 24, 7rtr 24, 7phr 12, 7n5p 4, 8d5q 4, …).

Measured damage, truth-vs-truth Kabsch on the emitted frame:

| pair | emitted frame | resolved-only |
|---|---:|---:|
| 7rtd/7rtr | **16.016 Å** | 0.478 Å |
| 7n9j/7na5 | 9.344 Å | 0.663 Å |
| 7n5c/7n5p | 6.761 Å | 1.177 Å |

Mechanism: `GROOVE = 180` counted from chain position 0, and several constructs
carry an unresolved signal peptide. 7rtd's heavy chain begins
`MAVMAPRTLVLLLSGALALTQTWAGSHSMRYFFT…` — 24 signal-peptide residues, exactly the
24 phantom CAs. **`src/peptide_rmsd.py:232` already solves this** by starting at
the first resolved heavy CA. This script diverged from two validated
implementations.

## B2 — atom correspondence keyed on kept-chain RANK, which is deposition order
Peptide kept rank takes values 0, 1 and 2 across the 53 records; heavy-chain rank
likewise. Realized on 3 of 13 multi-member families. `pep_keys` filters on member
A's peptide rank only and never consults B's.

For **7n9j/7na5 the script emits 52 "shared peptide atoms" that are the peptide in
7n9j and β2-microglobulin residues 1–9 in 7na5** — mean truth deviation 32.22 Å,
max 38.53 Å, in a correct common frame. The `len(pep_keys) < 8` guard passes
trivially because N/CA/C/O/CB match by name on any residue pair. The printed line
looks normal.

**`data/chain_selection.json` already holds per-chain roles** (MHC_I_HEAVY /
PEPTIDE / B2M) for 1084 records, cross-checked against this script's heuristic at
0 mismatches.

## B3 — same-state pairs emitted with no state label
Families are derived by *erasing* phosphorylation, so members can share a state.
The sandbox run emitted **7rzd/7s8f (both unphosphorylated)** and **7rzj/7s8a
(both SEP@4)**. With 7s8e present, 4 of 10 pairs in that family are same-state.

A differential loss on a same-state pair supervises crystal-form differences as
chemistry. Worse, with coupled noise and a shared sigma the two elements are the
same function of the same input, so `d_pred ≡ 0` and the term degenerates to a
constant equal to the crystal-form difference — inflating both `loss` and `tgt`
and destroying the "beating do-nothing" comparison that was built in as the
interpretable anchor.

## B4 — writes unconditionally, exits 0 on partial data
A missing npz prints "no npz, skipped" and the run continues. **Run on this
machine with the full 21-id list it silently produces a 2-family / 9-pair file and
a confident summary, because 14 of the 21 records are absent.** A training run
reading that file gets a differential term over 2 families while believing it is
the treatment arm — the silent-control-arm failure.

## Notable non-blocking findings
* **N1** — chemically equivalent atoms matched by name. For 7rzj/7s8a the SEP
  terminal oxygens give 2.08 Å name-matched versus **0.17 Å** best-permutation:
  1.9 Å of "signal" that is pure nomenclature. `score_phosbench.phos_rmsd`
  exists for exactly this.
* **N3** — `AA3` maps unknown residues to "X", collapsing 7s79 (E7P) and 7s7d
  (OSE), two different modifications, into one family.
* **N5** — `phospho_positions` is 0-based here and 1-based in
  `score_phosbench.phospho_sites`, with no convention stated. An off-by-one lands
  on the exact residue the project is about.

## The finding that affects the run itself
The index space was validated on the **validation** path (`crop_validation:
false`). The differential loss runs on the **training** path, which puts every
sample through `BoltzCropper`. Nothing in this repo verifies the cropper is an
order-preserving identity when nothing needs cropping. **This must be checked on
LS6 before any training run.**

## What was confirmed correct
The char-code atom-name decoder; the mask/remap construction (matches
`score_phosbench.py:106-115` exactly); the index-space claim; `atom_table()`
losslessness (no altloc or duplicate-key problems in this data); the SEP/SER index
shift genuinely tracked; and residue positions do align within a family, because
the npz `residues` array includes unobserved residues.

## The generalizable lesson
Three things were reinvented that the repo already had authoritatively: chain
roles (`chain_selection.json`), the groove window (`peptide_rmsd.py`), and the
frame definition (`structio.py`, whose docstring exists because that frame was
silently wrong once already). **Before deriving topology, chains or frames, search
the repo for an existing authoritative version and use it.**

## Consequence
Saif subsequently proposed replacing the Cartesian displacement target with signed
changes in peptide–groove Cα distances. That formulation is rotation and
translation invariant, so **B1 ceases to exist rather than being fixed**, and the
correspondence surface shrinks to chain identity plus Cα selection plus state
labels. The rewrite follows that design.
