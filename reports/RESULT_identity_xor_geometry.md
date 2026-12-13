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

---

## Addendum 2026-12-13: the reference conformer is intact, so `res_type` is the *only* thing missing

Measured after the above was written, and it narrows the claim rather than
widening it. Two features that a reader (and I) might assume the per-atom branch
also damages turn out to be untouched:

**1. All atoms of a modified residue still share ONE reference frame.**
`featurizer.py:710-722` keys `ref_space_uid` on `(token["asym_id"],
token["res_idx"])` — the **residue**, not the token:

```python
chain_idx, res_id = token["asym_id"], token["res_idx"]
if (chain_idx, res_id) not in chain_res_ids:
    new_idx = len(chain_res_ids)
    ...
ref_space_uid.extend([new_idx] * token["atom_num"])
```

Ten per-atom tokens of one SEP therefore get ten *tokens* but a single
*reference space*. Splitting into per-atom tokens does not scatter the phosphate
into its own coordinate frame.

**2. That reference conformer is chemically correct for SEP.** From
`data/processed/structures/7cir.npz`, the SEP at P4, all ten atoms
`is_present`:

| bond | reference conformer |
|---|---:|
| OG–P | **1.706 Å** |
| CB–OG | 1.410 Å |
| CA–CB | 1.539 Å |
| N–CA | 1.465 Å |
| CA–C | 1.503 Å |

Atom names `['N','CA','CB','OG','C','O','P','O1P','O2P','O3P']`. The OG–P
distance sits inside the 1.35–1.75 Å window the validity gate enforces. **The
model is handed a correct phosphoserine.**

### What this changes

The table above stands — the per-atom branch really does keep its bond graph and
really does discard `res_type`. What is now excluded is a *rival explanation* I
had left open: that modified residues reach the model with absent or degenerate
reference geometry. They do not. So:

> **Everything about a modified residue reaches the model except its
> residue-level identity. Atoms, names, elements, charges, chirality and a
> chemically correct reference conformer are all present, in one shared
> reference frame. The single missing feature is `res_type`, hard-coded to
> `unk`.**

Three consequences.

* **The fix is precisely targeted and low-risk.** `patches/atom_parent_typing.py`
  supplies `res_type` and changes nothing else — no tokenisation change, no atom
  list change, no reference-conformer change. It is the minimal edit that closes
  the one real gap, which is why it is preferred over the `is_standard` route
  that collapses ten tokens into one.
* **It deepens the backbone finding rather than explaining it away.** The model
  is *given* OG–P at 1.706 Å and still puts peptide bonds flanking that residue
  outside the covalent window 30% of the time against 5% elsewhere in the same
  peptide (`RESULT_the_defect_is_at_the_modified_bond.md`). A correct reference
  conformer is evidently not enough on its own when the token carrying it is
  typed `unk` — which is a sharper statement of the problem than "it lacks
  geometry", and one the fix speaks to directly.
* **The cause of the 3.9–4.2 Å detachment in the earlier parent-typed arm is NOT
  established.** I had attributed it to collapsed intra-residue bonds; with the
  reference conformer intact, that account is incomplete. Noted as open rather
  than patched over. The current patch keeps per-atom tokens and so does not run
  that risk either way.

---

## Addendum 2 — the model is NOT blind to the phosphate. Weakening my own framing.

The natural reading of everything above is "Boltz-1 has no phospho token, so it
cannot see phosphorylation." **That reading is wrong, and the code says so.**

`modules/encoders.py:418-467` embeds, per atom:

```python
atom_ref_pos = feats["ref_pos"]
... feats["ref_element"], feats["ref_atom_name_chars"].reshape(B, N, 4 * 64) ...
d = atom_ref_pos_keys - atom_ref_pos_queries      # pairwise reference geometry
p = self.embed_atompair_ref_pos(d) * v
```

and our config runs that encoder — `atom_encoder_depth: 3`,
`atom_feature_dim: 389`, `no_atom_encoder` unset and therefore `False`
(`configs/mhc1_eval_phosbench21.yaml:230,240,263`).

So the atom names `P`, `O1P`, `O2P`, `O3P`, their elements, their charges, and
their correct relative positions all reach the trunk through a three-layer atom
encoder. **The phosphate is in the input and it is identified as a phosphate at
the atom level.**

### The accurate statement

> Phosphorylation is **visible at the atom level and unnamed at the token
> level**. The model receives the phosphate's atoms, names, elements and
> relative geometry; what it lacks is the residue-level `res_type` that the MSA
> profile and the token-level pair representation key on.

That is a much narrower defect than "cannot see it", and it has to change what we
expect of the fix.

### What this implies — and it tempers the fix

If the information is present and the response is absent, then the failure is
not purely featurisation. It is layered, and the layers need different work:

1. **Featurisation** — `res_type = unk`. Real, minimal, fixable today. This is
   what `atom_parent_typing` addresses, and it is now clear that the fix is
   *principled* rather than a hack: a phosphoserine genuinely **is** a serine
   plus a phosphate, so "token says SER, atoms say there is a phosphate here" is
   a defensible encoding, not a lie.
2. **Training** — phospho examples are rare, and nothing taught the model that
   the phosphate moves the peptide. The information being present does not mean
   a mapping from it to a conformational change was ever learned.
3. **Sampling** — diffusion mode collapse. ConforMix (NeurIPS 2025) reports
   Boltz-1 "typically predicts only one distinct conformation", which is this
   project's own observation in someone else's words.

**Pre-registered consequence:** `parent` typing should help the **chemistry**
axis more than the conformational axis, because a residue-level identity is
exactly what a backbone prior needs, whereas producing a *different pose* also
requires (2) and (3). If the conformational axis moves little while chemistry
improves, that is the predicted result and not a disappointment — and it is
already consistent with the pre-registration that chemistry is the decisive axis
because its null is a covalent bond length.

It also means **4NNY/4NNX is the most informative record in the benchmark**: at
51% recovered (and surviving the validity gate) it shows the model *can* convert
atom-level phosphate evidence into the right displacement. Whatever is different
about that case is the lead worth chasing, because it is an existence proof that
the remaining gap is not architectural.

---

> **PREDICTION CORRECTED 2026-12-13, same day.** Addendum 2 above predicts that
> parent typing "should help the **chemistry** axis more than the conformational
> axis". **That is wrong.** `featurizer.py:744` short-circuits on
> `token["atom_num"] < 3` *before* `res_type` is consulted, so a per-atom token
> gets `mask_frame = False` whatever its type, and parent typing cannot restore
> the backbone frame. The corrected prediction is the reverse: parent typing
> should move the **conformational** axis if anything and leave the bond-violation
> rate essentially unchanged. See
> `reports/RESULT_three_defects_and_the_frame_fix.md`, which also identifies a
> third defect — the `is_standard` route builds the frame from (N, CA, CB) rather
> than (N, CA, C), because canonical-parent indices are applied to the
> modification's own atom array — and which is a mechanism for the 3.9–4.2 Å
> phosphate detachment this report had left open. The wrong prediction is left
> standing above rather than edited away.
