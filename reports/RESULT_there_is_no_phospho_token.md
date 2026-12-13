# The model has no token for a phosphate. A phosphoserine's residue identity is `UNK`.

> **STATUS: PENDING INDEPENDENT CONFIRMATION.** This is a source trace, not a
> measurement, and the entire diagnosis rests on it, so an auditor is verifying
> the same path from stock `git show HEAD:` independently. Nothing here goes in
> front of anyone until that returns. The claim is stated now so it can be
> checked, not because it is settled.

## The trace

Boltz-1 v1.0.0, `src/boltz/data/const.py`, the protein token vocabulary
(`tokens`) has **33 entries**: `<pad>`, the gap, the twenty standard amino
acids, `UNK`, and the nucleic acids. **There is no `SEP`, `TPO` or `PTR`.**

What therefore happens to a phosphoserine, in stock code:

| step | code |
|---|---|
| `schema.py`, modifications loop | `seq[idx] = "SEP"` |
| `parse_polymer` | `if res_corrected not in ref_res:` → **taken** |
| `parse_ccd_residue` | `type = const.unk_token_ids["PROTEIN"]` |

So the residue-identity channel reports **`UNK` — unknown amino acid**. Every
modified residue collapses to the same token. All phosphate information must
arrive through the reference-conformer atom features.

**This is not "the phospho embedding sits close to its parent's".** There is no
phospho embedding. I had planned an embedding-distance experiment and the source
answered the question for free, with a stronger result.

## It accounts for the whole behavioural picture

Per-position peptide response, against a within-state sampling floor of 0.093 Å
(`RESULT_it_is_not_insensitive.md`):

| input change | peptide shift | token it becomes |
|---|---:|---|
| `ala6` — **delete** the side chain | 1.736 Å | `ALA`, trained |
| `asp6` — ordinary acidic substitution | 1.793 Å | `ASP`, trained |
| `asn6` | 1.864 Å | `ASN`, trained |
| *reality, 7DYN vs 7CIQ, same sequence* | *1.523 Å* | — |
| **`sep6` — phosphorylate** | **0.701 Å** | **`UNK`** |

The model is not short of sensitivity at position 6. An ordinary substitution
moves the peptide **2.5× further than phosphorylation does, and further than
reality does.** Ordinary substitutions swap one trained token for another;
phosphorylation swaps a trained token for *unknown*.

It also explains, with no extra assumption:

- **Why mimics fail in the wrong direction.** A mimic installs a *strong, wrong*
  prior. Every mimic moves the peptide confidently away from the phospho
  deposit while `sep6` moves weakly toward it.
- **Why the error is deterministic.** `UNK` plus a fixed reference conformer is
  the same input every time: Arg62 misplaced 4.80 ± **0.076** Å over 20 samples
  and two seeds, 0 of 200 samples good.
- **Why restraints cap at 15–19% of one atom and 0% of peptide Cα**, and why
  they act on the *content* of a stated distance rather than on whether the
  model satisfies it. They are injecting a few bits through a side channel
  against an absent identity, not enforcing a shape.
- **Why six stacked pairs were significantly worse than one.** More tokens
  dilute an already marginal signal.
- **Why ordinary serine is near-perfect** (+0.026 Å, n=64) under the identical
  no-explicit-water conditions that the withdrawn solvation story could not
  distinguish.

## The intervention this implies, and it needs no retraining

If the defect is a missing token, spend an existing one: declare the modified
residue as its **parent** standard amino acid so it takes the standard-residue
branch and inherits SER's learned backbone prior, while keeping the phosphate
atoms in its reference conformer. `patches/parent_typing.py` has the full design.

That intervention **was already implemented in this repo and had never been
run.** Modes `off` (stock) and `prune` (atom channel only) had been executed;
`treatment` (typed as parent) and `sham` (typed as TRP) had not. Jobs **3674387**
and **3674388**, five arms each, seed 1212, n=20.

### Pre-registered, before either job finished

1. `treatment` > `prune` on the phospho arms, if identity is the defect.
2. `sham` should **not** beat `prune`. If TRP typing helps as much as SER
   typing, then what matters is merely *having* a standard token rather than the
   right one — a weaker claim, and worth knowing.
3. The non-phospho arms must be **bit-identical** across all four modes. Already
   verified identical between `off` and `prune`, twice.
4. If `treatment` moves **peptide Cα RMSD** — which nothing in this project has
   moved, including an oracle restraint — that is the first result on the goal
   metric.

## Limits, stated before the numbers exist

- **Single-sequence mode.** All chem runs log "Found explicit empty MSA …
  predictions will be suboptimal". All arms equally, so between-arm contrasts
  hold, but this is a different regime from the restraint work, which verified
  `N_msa 12424`. Any figure from these runs must say so.
- **Parent typing is a repair, not a solution.** SER's prior is not a
  phosphoserine's. It tests whether the missing token is the bottleneck; if it
  is, the real fix is a trained token per modification, and this is the evidence
  that would justify that cost.
- **The patch carries a real hazard**, named in the design doc: bonds and all
  six constraint families are indexed against the unfiltered CCD atom order
  before the patch drops OXT and re-sorts, and an index overflow does *not*
  raise. That remap is the first thing the auditor was told to verify.
- Boltz-1 v1.0.0 only. Whether later checkpoints or Boltz-2 tokenize
  modifications differently is **unchecked**, and is the obvious next question.

---

## UPSTREAM HAS NOT FIXED THIS. Boltz-2.2.0, the latest release, does the same thing.

My own standing rule says to check whether upstream already fixed a thing before
patching it. I had not. Downloaded `boltz==2.2.0` source (latest is 2.2.1) and
traced the same path:

**The vocabulary is unchanged.** `const.py` builds `tokens` from
`canonical_tokens`, which is the **twenty standard amino acids plus `UNK`** —
33 tokens in all, exactly as in v1.0.0. **No `SEP`, `TPO` or `PTR`.**

**The parse path is unchanged**, in `parse/schema.py`:

| v1.0.0 | v2.2.0 | |
|---|---|---|
| modifications loop | `seq[idx] = code` | line 1167 |
| `parse_polymer` | `if res_corrected not in ref_res:` | line 844 |
| `parse_ccd_residue` | `type = unk_prot_id` | lines 775, 778 |

**Two major versions later, a phosphoserine's residue identity is still `UNK`.**
This is not an artifact of our vendored checkout. It is how the current release
works.

### That answers the "try Boltz-2" track for free

Boltz-2 would not have fixed this, so there was no run to spend. The question
of whether a *newer model family* tokenizes modifications differently is still
open, but within Boltz it is settled.

### A stronger claim I was tempted by, and which the source does NOT support

`SEP` and `TPO` appear in v2's `const.ligand_exclusion`, alongside PEG
fragments, sulfate, phosphate ion, polyamines and buffer components — the
company of crystallization additives. `filter/static/ligand.py` uses that list
to drop chains, which looked like evidence that phospho structures were filtered
out of training.

**It is not.** The filter's first line is

```python
if chain["mol_type"] != const.chain_type_ids["NONPOLYMER"]:
    continue
```

so it only ever touches standalone **ligand** chains. A `SEP` inside a peptide
polymer is untouched. Phosphopeptides are **not** excluded from training by this
filter, and I am not claiming they are. (`PTR` is not even in the list.)

What survives is weaker and still worth one sentence: the only place the
codebase names these residues at all is a list of excludable additives, and
nowhere does it give them an identity.

### Why this makes the finding worth presenting

The defect is not a bug in one checkout, not specific to this peptide family,
and not specific to phosphorylation: **every modified residue in Boltz collapses
to a single `UNK` token.** Phosphoserine, phosphothreonine, phosphotyrosine,
methylated lysine, acetylated lysine — all the same token, distinguished only by
reference-conformer atoms. That is a general statement about how these models
consume post-translational modifications, which is the generalizable result the
project was asked for, and it holds in the current release.

---

# CORRECTION, 2026-12-13: two claims in this report were overstated

Saif pushed back on both, and he was right on both.

## 1. This was not a discovery. It was already known here.

`patches/parent_typing.py` is dated **2026-12-10** and its entire premise is that
a modified residue types as `UNK`. This report is dated 2026-12-12. The project
knew the vocabulary fact two days before this file called it a finding, and it is
discussed upstream as well. **It is background, not a result**, and it must not
be presented as a discovery in any talk or message.

## 2. "Root cause" was never demonstrated. No experiment has tested it.

This report, and `LEDGER_every_direction.md`, described the missing token as the
root cause. **Nothing established causation.** The evidence was a mechanism story
plus a pattern of consistent observations, which is a hypothesis.

The only intervention that gave the residue an identity was parent typing, and it
**did not improve conformation** — and was invalid as run anyway, detaching the
phosphate in 120/120 samples on the `predict` path. So the correct status is:

> **Plausible mechanism, never tested.**

Every phrase in this project claiming the missing token *is* the cause, or that
it was *proved* or *confirmed*, is withdrawn.

## 3. And the test had been built, then left unrun — with a trap in my plan

`scripts/retype_processed.py` existed and **had never been run**. Its header
explains why the obvious route fails: the training and evaluation path loads
preprocessed `.npz` files directly and never calls `parse/schema.py`, so
`BOLTZ_PARENT_TYPING=treatment` on an eval job *runs cleanly, changes nothing,
and produces numbers identical to the off arm* — a false negative that looks like
a result. Only the `boltz predict` chemistry arms were ever affected by that
variable.

It also kills the experiment I had been calling "the one-line fix" for days.
I had proposed a `type_only` arm: **emit the parent token while keeping
`is_standard=False`**, to change identity without touching the bond graph. That
**cannot work**. `tokenize/boltz.py`'s non-standard branch *hard-codes*
`res_type=unk_id` and never reads the residue's own `res_type`. Setting
`res_type` alone is a no-op. `is_standard=True` is mandatory, and it is what
moves the residue onto the branch that reads `res_type`, `atom_center`,
`atom_disto` and `atom_num` — retaining every phosphate atom, with no index
rewritten, so the aliasing bug that broke the predict-path patch cannot occur.

I had the mechanism backwards: I believed typing a residue standard collapses its
atoms to one token and detaches the phosphate. On **this** path it does not.

## What is now running

Both typed datasets are built and verified (atoms and coords byte-identical to
source; 18 records, 20 residues retyped; every one reads back as the intended
parent, `is_standard` True, `atom_center` on CA, `atom_num` unchanged), and three
eval arms are queued on the **11-pair benchmark** rather than on 7DYN alone:

| arm | dataset | job |
|---|---|---|
| `pb_off` | `data/processed` | 3674960 |
| `pb_treat` | `data/processed_typed_treatment` | 3674961 |
| `pb_sham` | `data/processed_typed_sham` (SEP→TRP) | queued behind the 3-job limit |

Confidence is **off** in all three, which the script's own header requires: a
typed residue's stored atom order (`N CA CB OG C O …`) does not match
`ref_atoms["SER"]`, so the featurizer builds the frame `(N, CA, CB)` instead of
`(N, CA, C)`. Frames are consumed only by `model/loss/confidence.py`, so the bug
is inert with confidence off and **not** inert with it on. Job 3674946, submitted
earlier with confidence ON, is therefore **not a valid comparator** for these
three and must not be used as the off arm.

This is the first actual test of the hypothesis, and it either survives or it
does not.
