# Three defects, not one — and parent typing fixes only the first

**Status 2026-12-13: read out of source on the cluster, plus one atom-order check
against our own preprocessed data. No GPU. Not audited. Nothing sent to Ernest or
Dima.**

**This report CORRECTS a pre-registration I wrote earlier today**, before the
typing run was submitted. That is the point of writing predictions down.

## The three defects

`featurizer.py:742-760`, upstream, unmodified:

```python
res_type = const.tokens[token["res_type"]]

if token["atom_num"] < 3 or res_type in ["PAD", "UNK", "-"]:
    idx_frame_a, idx_frame_b, idx_frame_c = 0, 0, 0
    mask_frame = False
elif (token["mol_type"] == const.chain_type_ids["PROTEIN"]) and (
    res_type in const.ref_atoms
):
    idx_frame_a, idx_frame_b, idx_frame_c = (
        const.ref_atoms[res_type].index("N"),
        const.ref_atoms[res_type].index("CA"),
        const.ref_atoms[res_type].index("C"),
    )
```

| # | defect | mechanism | consequence | fixed by parent typing? |
|---|---|---|---|---|
| 1 | **no identity** | `res_type = unk` hard-coded on every per-atom token; `res["res_type"]` never read | no state-dependent conformational response | **yes — this is exactly what it supplies** |
| 2 | **no frame** | a per-atom token has `atom_num == 1`, so `atom_num < 3` short-circuits **before `res_type` is consulted** → `mask_frame = False` | a modified residue contributes **no backbone frame at all** | **no** |
| 3 | **wrong frame** (only on the `is_standard` route) | `const.ref_atoms[res_type].index(...)` returns indices into the **canonical parent's** atom list, applied to the **modification's own** array | skewed local frame; the phosphate, being furthest out, lands worst | n/a — the current patch avoids this route |

## Defect 3 explains the detachment I had logged as OPEN

Checked, not reasoned about:

```
SER canonical order : ['N', 'CA', 'C', 'O', 'CB', 'OG']   -> frame indices (0, 1, 2)
SEP actual order    : ['N', 'CA', 'CB', 'OG', 'C', 'O', 'P', 'O1P', 'O2P', 'O3P']
SER's (0,1,2) applied to SEP gives frame atoms: ['N', 'CA', 'CB']
SEP in const.ref_atoms? False
```

In SEP, **`C` is at index 4 and index 2 is `CB`**. So typing a phosphoserine as
`is_standard` with `res_type = SER` builds its backbone frame from
**(N, CA, CB)** instead of (N, CA, C). Every atom placed relative to that frame
inherits the skew, and the phosphate — the furthest atom from the frame origin —
inherits the most of it.

That is a mechanism for the **3.9–4.2 Å OG–P detachment in 120/120 samples** of
the earlier parent-typed arm, which I recorded as "cause not established" earlier
today. It is a silent index-vs-name bug: nothing raises, because SER has ≥3
atoms and `index("C")` succeeds.

## The correction to my pre-registration

Earlier today, in `RESULT_identity_xor_geometry.md`, I wrote:

> "`parent` typing should help the **chemistry** axis more than the
> conformational axis, because a residue-level identity is exactly what a
> backbone prior needs."

**That is wrong, and the code says so.** `atom_num < 3` is evaluated first and is
true for a per-atom token whatever its `res_type`. Parent typing therefore cannot
restore the frame, and the frame is the backbone-geometry machinery. The
corrected prediction is the reverse:

> **Parent typing can only act on defect 1. It should move the CONFORMATIONAL
> axis, if anything, and should leave the `touching`-bond violation rate
> essentially unchanged — because the branch that governs backbone frames never
> consults `res_type`.**

If the typing run comes back with chemistry unchanged, that is now the
**predicted** result and must not be read as the fix failing. If chemistry *does*
improve, the mechanism above is incomplete and I should find out why before
claiming the fix works.

The earlier prediction is left in place in that report with a pointer here,
rather than edited away.

## The fix defect 2 actually needs: frames by atom NAME

Defect 2 is the one that plausibly causes the measured backbone damage —
`touching` bonds outside the covalent window 30.0% of the time against 5.1% for
bonds in the same records, 11/11 records, p = 0.0010
(`RESULT_the_defect_is_at_the_modified_bond.md`). A residue that carries no frame
is absent from every frame-based term, so during training the model was never
properly penalised for getting its local backbone geometry wrong, and at
inference it has no frame to reason from.

**Proposed patch — resolve frame atoms by name within the residue, not by
canonical index within the parent.** For the per-atom-token group belonging to one
modified residue, locate `N`, `CA`, `C` in that residue's own atom array by name
and build the frame from them. This:

* needs **no** new token type and no vocabulary change;
* is **correct by construction for defect 3 as well**, since a name lookup cannot
  pick CB when it asks for C;
* is parameter-free and requires no retraining to *apply*, though whether an
  un-finetuned model benefits is an empirical question — the frame was absent
  during its training too;
* degrades safely: if any of N/CA/C is missing or unresolved, keep
  `mask_frame = False`, which is exactly today's behaviour.

The risk to state plainly: frames feed the confidence heads and frame-based
losses, so switching them on for residues that never had them during pretraining
may shift predictions in ways unrelated to chemistry. It therefore needs the same
treatment as any other arm — a sham, the validity gate, and the controls — and it
must **not** be combined with parent typing in one arm, or defects 1 and 2 become
unattributable. One at a time.

## Status of the planned run
`scripts/ls6_typing.slurm` is unchanged and still worth running: it tests defect 1
cleanly, with `sham` as its specificity control, and its `typing_off` arm doubles
as the 50-sample keyed baseline. Only the *expected direction* of its chemistry
axis has changed, and that change is recorded here before the run.

## Limits
* Whether `mask_frame` affects **inference** or only the training loss and the
  confidence heads is **not** established here. If frames are inference-inert in
  Boltz-1, defect 2 is a training-time explanation for the backbone damage and
  the frame patch would need fine-tuning to pay off. **This is the next thing to
  read in the source, and it decides whether the frame patch is worth GPU time.**
* The atom order check is on `7cir`'s SEP in our own preprocessed npz. Other
  modifications (TPO, PTR, OSE, E7P) are very likely ordered the same way, but
  only SEP was checked.
* Defect 3 is inferred from the index arithmetic, not measured by rebuilding a
  frame and observing the detachment. It is a strong mechanism for an already
  measured 120/120 effect, not an independent measurement of it.

---

## CORRECTION, same day: frames never enter structure prediction

The "Limits" section above named the deciding question — whether `mask_frame`
affects inference or only the loss and confidence heads — as the next thing to
read. Read now, and **it defeats the frame fix as proposed**.

`frames_idx` and `frame_resolved_mask` occur in exactly three files:

```
boltz-src/src/boltz/model/loss/confidence.py
boltz-src/src/boltz/model/loss/validation.py
boltz-src/src/boltz/model/modules/confidence_utils.py
```

They appear **nowhere** in `modules/diffusion.py`, the trunk, or any other part
of the structure-prediction path. Boltz-1's diffusion objective is
coordinate-based (weighted MSE plus smooth-LDDT), not a frame-aligned error like
AF2's FAPE.

### What that changes

* **Defect 2 does not cause the backbone damage.** Not at inference, because
  frames are not read there; and not during training, because the structure loss
  is not frame-based. **The 30%-vs-5% bond-violation effect therefore has NO
  established mechanism again.** I had it attributed for about twenty minutes.
* **The frame patch is not a fix for chemistry** and should not be built as one.
  Proposing it on the assumption that frames were load-bearing for geometry was
  the error; the assumption was testable in one grep and I wrote the proposal
  first.
* **Defect 2 is still real, but its consequence is CONFIDENCE, not geometry.**
  Every modified residue carries `mask_frame = False`, so the PAE/PDE heads have
  no frame at precisely the residue under study.

### The consequence that is actually worth something

**Best-of-N selection by confidence is blind at the phosphosite.** If PAE/PDE
cannot score the modified residue, then ranking samples by confidence cannot
prefer the one that places the phosphate correctly — it is ranking on everything
except the thing we care about.

That bears directly on a load-bearing claim in this repo: *"none of 100 samples
recovers the correct P6"*. A failure of **ranking** and a failure of
**generation** are different failures with different fixes, and this project has
been reading the first as the second. The check is cheap and needs no new run:
take an existing 100-sample arm, score every sample against the crystal, and ask
whether the best-available sample is much better than the confidence-selected
one. If it is, the generator is fine and the selector is broken.

**That is now a higher-value experiment than the frame patch, and it costs no GPU
time at all.**

### Corrected status of defect 2

| | |
|---|---|
| real? | yes — `mask_frame = False` for every per-atom token |
| causes the backbone damage? | **no** |
| causes degraded confidence at modified residues? | yes |
| worth patching? | only if confidence-based ranking is shown to matter, by the zero-GPU check above |
