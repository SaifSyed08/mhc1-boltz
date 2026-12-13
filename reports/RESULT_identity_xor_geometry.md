# Boltz-1 cannot give a modified residue both a chemical identity and its own atoms

**Status 2026-12-13: read out of pristine upstream source, not measured. Not
audited. Nothing sent to Ernest or Dima.** The claim is about what the code does,
so it is checkable by reading `boltz-src/src/boltz/data/tokenize/boltz.py` and
needs no GPU; the *consequences* cited below are measurements that already exist
in this repo.

## The constraint

`BoltzTokenizer.tokenize`, upstream v1.0.0, unmodified (`git diff` on the file is
empty):

```python
if res["is_standard"]:
    token = TokenData(..., res_type=res["res_type"], ...)   # ONE token per residue
    ...
# Non-standard are tokenized per atom
else:
    # We use the unk protein token as res_type
    unk_token = const.unk_token["PROTEIN"]
    unk_id = const.token_ids[unk_token]
    for i, atom in enumerate(atom_data):
        token = TokenData(..., res_type=unk_id, ...)        # ONE token per ATOM
```

The two branches differ in **two** things at once, and a residue must take one
branch or the other:

| | tokens | identity channel | bond graph |
|---|---|---|---|
| `is_standard = True` | one for the whole residue | `res["res_type"]` is read | the residue's internal bonds become self-loops |
| `is_standard = False` | one per atom | **hard-coded `unk`** — `res["res_type"]` is never read | intact |

> **A modified residue in Boltz-1 can have a chemical identity, or it can have
> its atoms as tokens with a working bond graph. It cannot have both. The
> non-standard branch does not merely lack a phospho token — it discards the
> residue's own `res_type` field, which the preprocessed data does carry.**

## Why this is the stronger version of a claim we already had

`RESULT_there_is_no_phospho_token.md` established that the 33-entry vocabulary has
no SEP/TPO/PTR, so a phosphoserine is typed `UNK`. True, and found for zero GPU
time. But it invites the obvious reply: *then add a token, or type it as its
parent.* This file is why that reply does not work in v1.0.0, and it names what
would.

It also retro-explains a result that has been sitting unaccounted for.
`RESULT_chem_intervention.md` measured that at P4 Boltz-1 **does** discriminate
standard substitutions (ASP, p = 0.004) but **not** phosphate against alanine
(p = 0.20, 0.14). Those two cases are not two strengths of one signal — they use
different code paths. A standard substitution changes `res_type` and reaches the
trunk. Phosphorylation moves the residue onto the per-atom branch, where every
token is `unk` and the chemistry survives only in atom-level features and the
bond graph. The model is not weakly sensitive to the phosphate at the token
level; at the token level it is not told.

And it explains why the obvious fix already failed. `parent_typing.py`'s
`treatment` arm types SEP as SER, which necessarily sets `is_standard = True`,
which collapses the residue's ten atoms into one token — so the OG–P bond becomes
a self-loop and survives only in a potentials term that `--no_potentials`
disables. Measured: **OG–P at 3.9–4.2 Å against a 1.54 Å bond, in 120 of 120
samples** (`RESULT_typing_detaches_phosphate.md`,
`RESULT_typing_collapses_tokens.md`). That was read at the time as "typing
damages placement". It is better read as the architecture refusing to supply
identity and geometry together.

## What it names as the fix

Break the coupling: in the non-standard branch, type each atom token by the
residue's **parent** standard residue instead of `unk`, and change nothing else —
per-atom tokenisation, bonds, centers, disto atoms, frames, coordinates and the
processed `npz` all stay as they are.

This is **parameter-free**. It reuses an embedding row that is already trained
(SER's), adds no vocabulary entry, and needs no retraining. Three properties
follow that matter for this project specifically:

1. **It is not subject to the train-leakage objection.** Every phosphopeptide
   structure in this benchmark is in TRAIN
   (`RESULT_the_finetune_was_never_evaluable.md`), which is what makes a
   training-based fix so hard to interpret here. An inference-time change that
   adds no parameters and sees no labels is measurable anyway.
2. **It is on the shared tokenizer**, so it is live on the training/validation
   path as well as `boltz predict`. `patches/parent_typing.py` edits
   `data/parse/schema.py`, which the eval path never calls — the false negative
   that `scripts/retype_processed.py` exists to work around.
3. **It transfers.** The same two branches, with the same hard-coded `unk`, are
   present in current Boltz (`LEDGER_every_direction.md`: identical 33-token
   vocabulary and parse path in 2.2.0), so this is not a v1.0.0 quirk.

`patches/atom_parent_typing.py`, four arms, env-gated and default off:

* `off` — upstream.
* `parent` — SEP→SER, TPO→THR, PTR→TYR, OSE→SER, E7P→SER.
* `shared` — only atoms whose **name** also exists in the parent get the parent's
  token; P/O1P/O2P/O3P stay `unk`. More chemically literal, and it separates
  "this residue is a serine" from "these atoms are serine atoms".
* `sham` — the **wrong** parent (TRP), with an identical atom list and identical
  tokenisation.

**The sham is load-bearing, not decoration.** The `parent` arm changes about ten
of a 10-mer peptide's roughly nineteen tokens, so almost any difference it
produces could be attributed to perturbing the token sequence rather than to
naming it correctly. A freshly invented token could not play this role, because
it would carry no trained identity at all — which is the same reason adding a
genuine SEP token requires retraining and this does not.

All three anchors verified to match exactly once against the live tree
(`--check`, 2026-12-13). **Not yet applied**: applying it changes the `boltz-src`
state, and the two queued keyed-noise jobs would then correctly die at the
patch-state guard.

## How it will be judged

The same instrument as everything else in this push: matched noise
(`src/keyed_noise.py`), the signed projection on the crystal displacement
(`scripts/score_state_contrast.py`), and **the five non-responsive control pairs**
— 7rzd/7rzj, 5iek/5ieh, 7s7e/7s7f, 3fqw/3fqx, 7s8f/7s8a, whose crystals agree to
0.084–0.290 Å. A fix that raises the state response on those is manufacturing
motion, not recovering it, and only a set containing both regimes can tell the
difference.

Pre-registered, so it cannot be reinterpreted afterwards:

* **`parent` must beat `sham`**, or the effect is token perturbation and not
  identity. This is the primary comparison; `parent` vs `off` is secondary.
* **Chemical validity gates the arm before any structural claim**: backbone
  C(i)–N(i+1) in 1.20–1.45 Å and the OG–P bond near 1.54 Å, checked in *every*
  sample, per the standing rule. `parent` keeps per-atom tokens, so unlike
  `treatment` it should NOT detach the phosphate — and if it does, the arm is
  refused rather than reported.
* **The controls must stay quiet.**

## Limits
* This is a reading of source. It predicts that supplying identity will change
  the output; it does not establish that the change is in the right direction,
  and the architecture being wrong is not evidence that fixing it is sufficient.
* `TPO` and `PTR` appear in **zero** training records, so their parent rows are
  listed for safety, not because they can be tested here.
* The `parent` arm asserts that the phosphate atoms are serine atoms, which is
  chemically false. That is what the `shared` arm exists to bound.
* Nothing here addresses the *sampling* half of the problem
  (`RESULT_capacity_vs_assignment.md`): identity is a conditioning fix, and the
  backbone failure was diagnosed as an assignment failure.
