> **THE CAUSAL CLAIM IS DEAD — see `RESULT_token_hypothesis_is_dead.md` (2026-12-13).**
> The eval-path arms ran 2026-12-11 on 99 records. On the only attributable
> contrast — identity alone, SEP-as-SER against SEP-as-TRP, with tokenization and
> frames held identical — the difference is **+0.0017 Å (3/7, p = 1.0)**. The
> correct parent identity buys nothing over a deliberately wrong one. The
> tokenization description below is accurate and is **background**, known upstream
> and in `patches/parent_typing.py` before this report was written.

# Typing a modified residue deletes its side chain from the model's view

2026-12-12. **Zero GPU** — read from processed features already on disk.

Answers the question left open when the detachment mechanism was withdrawn: with
the ester bond intact, **why does parent typing still cost placement?**
(`prune` 2.56 Å / pepCα 0.609 against `treatment` 3.45 / 0.931.)

## Measurement

`tokenize/boltz.py:73` branches on `if res["is_standard"]:` — a standard residue
becomes **one** token carrying `res_type`; a non-standard one becomes **one token
per atom**. `parse/schema.py` sets `is_standard` False for `prune` and True for
`treatment`/`sham`. Counted from each arm's
`processed/structures/sep4_sep6.npz`, i.e. what the model was actually given:

| arm | residues | atoms | **tokens** | each SEP position |
|---|---:|---:|---:|---|
| `off` | 386 | 3190 | 406 | 11 atoms, std=False → **11 tokens** |
| | | | | *(`off`'s extra atom is **OXT** — a terminal carboxyl oxygen on internal residues 4 and 6, chemically spurious; cf. upstream issue #94)* |
| `prune` | 386 | 3188 | 404 | 10 atoms, std=False → **10 tokens** |
| `treatment` | 386 | 3188 | **386** | 10 atoms, std=**True** → **1 token** |
| `sham` | 386 | 3188 | **386** | 10 atoms, std=True → **1 token** |

**Typing collapses each phosphoserine from 10 tokens to 1**, losing 18 tokens
across the two sites. The phosphate atoms remain in the structure — atom counts
are byte-identical at 3188 across `prune`/`treatment`/`sham`, confirming
`const.py:364`'s claim of an identical atom set from the features rather than
from the comment — but they have **no token-level representation**. The single
token that replaces them is typed `SER` (or `TRP` in the sham), neither of which
has a phosphate at all.

## What it is consistent with

*(Causal language is deliberately avoided here: see Not claimed. The
representational fact is measured; its share of the placement damage is not.)*

- **The placement cost.** The model has no token through which to attend to the
  phosphate atoms; they are positioned from a residue template and a token that
  denies their existence. Consistent with `treatment` being worse than `prune`,
  though not shown to be the cause.
- **`sham` being worst** (4.30 Å) fits the same picture: its one token says TRP,
  maximally wrong for a phosphoserine.
- **The damage is not local.** `treatment` degrades the *whole* peptide
  (pepCα 0.931 vs 0.609), which a purely side-chain defect would not do. Removing
  18 tokens does change the pair representation globally, so that is a plausible
  route — but the link to the measured pepCα gap is argued, not demonstrated.
- **Typing simultaneously *fixes* backbone geometry** (peptide C–N, properly
  scoped to this peptide: **19/20 → 1/20** of the 22/60 → 1/60 total, since
  `RESULT_typing_four_arms.md:18` attributes 19 of the 22 breaks to `sep4_sep6`
  and this report concerns only that record): a standard residue inherits correct
  template bonded geometry. Typing repairs the mainchain and erases the side
  chain — different bonds, so both results stand.

## The consequence that matters most

**In Boltz-1, residue identity and tokenization are inseparable.** A residue
cannot be typed without collapsing its atoms to one token — and `is_standard`
drives **at least four** coupled things, not two. Diffing the residues arrays,
`prune` → `treatment` changes `res_type`, `is_standard`, **`atom_center`
(3120 → 3121)** and **`atom_disto` (3120 → 3124)**: the token's centre atom
becomes CA and the distogram reference becomes CB, plus the frame changes
recorded in `RESULT_typing_four_arms.md`. (`treatment` vs `sham` differ in
`res_type` alone, 17 vs 19, which independently validates `const.py:364`.)
**This makes the inseparability stronger than first stated.** So the question "does giving the model the right
residue identity help?" **cannot be answered in this architecture** — every
experiment that supplies an identity also deletes the side chain's
representation, and the two effects have opposite signs.

This retires the parent-typing idea as a *position* fix, on a mechanism rather
than on an outcome. It also identifies the change that would be needed: a
per-atom tokenization that still carries a residue type, which is a code change
to `tokenize/boltz.py`, not a configuration.

It is also the second time today token count has turned out to be the hidden
variable — the Protenix conditioning ladder was confounded the same way
(404/412/430 tokens across arms, `RESULT_triangulation_works.md` retraction).
**Standing rule: count the tokens before comparing arms.**

## Not claimed

- **This is a representational fact, not a proven cause of the 0.89 Å gap.** The
  confound is unavoidable by construction: typing and token collapse cannot be
  separated without modifying the tokenizer, so no control can hold one fixed
  while changing the other. What is established is the mechanism's existence and
  size, not its quantitative share of the damage.
- One record, one peptide, two modified positions.
- The token counts are exact and reproducible; the placement numbers they explain
  are n=10 per arm, potentials on.
- **Independently audited 2026-12-12.** The auditor replicated
  `BoltzTokenizer.tokenize()` and, decisively, checked the model's own
  token-level output arrays — `plddt_*.npz['plddt'].shape` gives
  **406 / 404 / 386 / 386**, matching the counts above. It also found the atom
  record arrays byte-identical across `prune`/`treatment`/`sham`
  (sha256 `97add64cbdd68d31`), so "identical atom set" is literally true rather
  than merely equal in count. It could not break the result; the edits it
  required are above.
