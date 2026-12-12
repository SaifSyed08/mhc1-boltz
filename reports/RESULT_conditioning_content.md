# The constraint channel reads a lower bound only, and P4 error tracks how wrong it is

2026-12-12, **rewritten the same day after an independent audit invalidated the
framing.** Jobs 3672188 (seed 202) and 3672196 (seeds 303/404/505),
`protenix_base_constraint_v0.5.0`, 7DYN.

> **What this file claimed, and why it was wrong.** It reported a 0.26 Å effect
> of restraint *content* "beyond the effect of merely having restraints
> present", using a `[2.0, 30.0]` arm as the presence-only control. **The
> checkpoint ignores `max_distance` entirely**, so that arm transmitted
> `min = 2.0` — content, not silence. **The experiment contained no
> presence-only control.** Every measurement in the old version reproduced
> exactly; the interpretation did not survive.

## The finding that forced the rewrite

Read straight from the trained weights
(`protenix_base_constraint_v0.5.0.pt`, `weights_only=True`):

```
constraint_embedder.contact_atom_z_embedder.weight   (128, 2)
   col0  min_distance : 128/128 nonzero,  L2 = 5.788846
   col1  max_distance :   0/128 nonzero,  L2 = 0.000000   <-- bit-exact zero
constraint_embedder.contact_z_embedder.weight        (128, 2)
   col0 : 0/128 nonzero, L2 = 0.000000
   col1 : 128/128 nonzero, L2 = 4.929083
```

The atom-contact feature is `continuous`, passed unchanged into a
`LinearNoBias(2 → 128)` whose channel 1 is `max_distance`. **That column is
exactly zero, so `max_distance` has no effect on the forward pass.** The
mirror-image asymmetry in the *token*-level embedder (col0 zero, col1 trained)
rules out a transpose misreading: atom contacts read **min only**, token contacts
read **max only**.

**So the whole "window" vocabulary was wrong.** A demand written `[2.2, 3.2]` is
read as "≥ 2.2". Nothing was ever asked to stay *under* anything.

## What the arms actually said, and what came back

All three name the **same three atom pairs**, so restraint count, atom pairs and
tokenization are identical. They differ only in the transmitted lower bounds.
Seed 202, n=10 each — **one seed, so this is a within-seed comparison**:

| arm | transmitted mins | mean \|min − crystal\| | P4 P error |
|---|---|---:|---:|
| `v2` | 2.2 / 3.97 / 3.99 | **0.498** | **1.659** |
| `wide` | 2.0 / 2.0 / 2.0 | **1.885** | **1.924** |
| `sham` | 6.2 / 7.97 / 7.99 | **3.502** | **2.437** |
| `free` (no restraints) | — | — | 2.725 |

**P4 error is monotone in how wrong the transmitted bound is.** That is the
result: content sensitivity with a dose-response, on a channel whose mechanism is
now identified. Crystal targets for reference: 2.698 / 4.471 / 4.486.

The ordering survives a **frame-free** measure (rms deviation of the P4-P → MHC
Cα distance profile from crystal, no superposition at all): `v2` 1.057, `wide`
1.197, `sham` 1.353, `free` 1.513. And per-arm MHC Cα fit rmsd is flat
(0.1707–0.1724), so none of this is a superposition artefact.

## The powered contrast, correctly described

At n=30 (3 seeds × 10 draws), `v2` **1.864 ± 0.427** vs `wide` **2.124 ± 0.299**:
difference **+0.261 Å**, replicating in all three seeds. **This is
content-vs-content, not content-vs-presence.**

Statistics, with the estimand named:

- Unstratified permutation **p = 0.0056**; iid bootstrap 95% CI
  **[+0.087, +0.455]**.
- The **correct stratified (within-seed) permutation is p = 0.0011**, and the
  **cluster bootstrap over seeds gives [+0.147, +0.473]** — both *stronger* than
  what was quoted, so the original numbers were conservative.
- **But "n=30 per arm" overstates the replication.** There are **three seeds**.
  A seed-level paired interval is **[−0.197, +0.718], t(2) = 2.451, p = 0.134**,
  and an exact sign test on 3 seeds cannot beat p = 0.25 by construction.
  **Defensible phrasing: significant conditional on these three trunks; three
  seeds are too few for an interval that generalises.**

## Two readings from the old version that are now dead

- **"The correct restraints are almost never satisfied" was meaningless, not
  merely wrong.** It scored against an upper bound multiplied by zero. Scored
  against the transmitted *lower* bound, `v2` is 30/30, 30/30, 10/30 — but a
  lower bound of 2.2 Å on a pair that sits at 5 Å is satisfied trivially, so
  **"compliance" carries no information in either direction** and should simply
  not be reported for this channel. The "realized distances don't predict
  position" paradox dissolves with it: `wide` only looked bad because it was
  scored against a 30 Å midpoint it never requested.
- **No directional mechanism can be claimed at all — including the audit's.**
  The audit that corrected this report argued that a lower bound "can only
  repel", making the inherited cos **+0.955** toward Glu63 OE2 the cosine with a
  direction the mechanism cannot push. **That does not follow either.** The
  constraint is not a potential: `embedders.py:425-432` computes
  `z_contact_atom = contact_atom_z_embedder(...)` and **adds it to the pair
  representation** `z_constraint`. It is *learned conditioning*, so the mapping
  from the scalar to the structure is whatever training made it — a trained
  embedding of `min = 2.2` can perfectly well encode "these atoms are in contact
  at about 2.2 Å, place them close". Repulsion-only is force semantics imported
  into an embedding.

  So **both** the original "directional nudge" reading and its correction are
  unsupported, for the same reason: neither attraction nor repulsion is derivable
  from the architecture. The cosines reproduce as numbers (0.955 from `free`,
  0.981 from `wide` toward Glu63; 0.407/0.306 toward Arg62) and are reported here
  as geometry only. **What the channel does with its scalar is learned and
  unknown**, which is exactly why the dose-response above is the result and the
  mechanism is not.

## Open: the control that was missing

**Job 3672277** runs the real presence-only arm — the same three pairs with
`min_distance = 0`, which embeds to exactly zero (the pad for an unconstrained
pair is `(0,0)`) while still naming the same residues and so still
re-tokenizing them. That isolates presence-via-tokenization from transmitted
content. Until it reads out, **no claim of the form "content beyond presence" is
supported.**

## Not claimed

- **Restraints are crystal-derived. This is not blind prediction**, and not a
  method for improving a structure you do not already know.
- Three seeds. The dose-response table is a **single seed**, n=10 per arm.
- Absolute values are seed-sensitive (`v2` is 1.659 at seed 202 and 1.864 across
  303/404/505), which is why contrasts are only quoted within a seed set.
- Compliance figures are seed-202 and were previously printed beside an
  n=30 headline without saying so.
- The rms-from-crystal figures are rms of the **arm-mean** distances, not
  per-sample.
- Specific to `protenix_base_constraint_v0.5.0`; the default checkpoint ignores
  these restraints entirely (`RESULT_protenix_constraint_dead.md`).

## The standing rule this produced

**Before comparing conditioning arms, confirm the feature you varied has a
nonzero weight.** One `torch.load` would have caught this before the GPU time
was spent. It is the same class of error as the token confound that retracted
`RESULT_triangulation_works.md` — the arms were equalised on everything visible
in the input JSON, and nobody checked what the trained model actually reads.
