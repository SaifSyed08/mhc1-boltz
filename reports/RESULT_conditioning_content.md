# PARTIAL RETRACTION 2026-12-12 (same day) — the resolution section is NOT USABLE

An independent audit reproduced every measurement here exactly — including all
three p-values by **full exact enumeration of all 184,756 splits** — and found
three things that invalidate the conclusions built on them.

> **RESOLVED 2026-12-12 by job 3672965.** `g63_free` has now been run at seed
> 202: **2.874 ± 0.409** (seed 101 gave 2.725, so the seed effect on this arm
> alone is **+0.149 Å** — comparable to the content effect, which is its own
> warning about n=10). The within-seed contrast is **null − free = −0.129 Å,
> p = 0.469, 95% CI [−0.458, +0.195]**. That CI **excludes the +0.261 Å content
> effect**, where the audit's cross-seed version contained it. So the equivalence
> claim is now supported on a matched comparison: **presence and tokenization
> alone buy nothing.** The direction even reverses slightly. Everything else
> below stands as withdrawn — "monotone throughout", the badly-wrong-bound
> pocket result, and the min-only mechanism.

**FATAL AS ORIGINALLY PUBLISHED (bookkeeping, mine): `g63_free` was never run at seed 202.** It ran at
**seed 101**, job **3671190**, 2026-12-11 20:35 — a day before the other four arms
(jobs 3672188 / 3672277, seed 202). The resolution table is headed "All arms seed
202, n=10" and **that is false for the one arm carrying the headline inference**.
So "null vs free: +0.020, p = 0.879 → presence and tokenization buy nothing" is a
**cross-seed** comparison, in a report whose own *Not claimed* section says
contrasts are only quoted within a seed set. It breaks its own rule on its
load-bearing contrast. It is independently fatal on power: the 95% bootstrap CI
for null−free is **[−0.217, +0.271]**, which **contains this report's own +0.261 Å
headline content effect**, and power to detect a true 0.20 Å presence effect is
**31%**. A non-significant result is not evidence of equivalence — these data
cannot exclude a presence effect as large as everything attributed to content.
**Four separate conclusions were drawn from that one underpowered test.**
`g63_free` at seed 202 is now running as job **3672965**.

**"Monotone throughout" is not supported step by step.** Exact permutation with
Holm correction over the four rungs: free→null p = 0.879; null→sham **0.044**
(adj. 0.133); sham→wide **0.00002** (adj. 0.0001); wide→v2 **0.134** (adj. 0.268).
**Only one rung survives correction** — and it is the middle one. The bottom rung
and the **top rung (wide→v2, the best arm)** are both noise at n=10. Honest
phrasing: *one rung established, one marginal, one not.* Likewise **"even a badly
wrong bound beats no bound" is not presentable**: +0.308 Å, exact p = 0.044, but
Holm-adjusted **p = 0.13** with a CI lower bound of 0.048.

**The mechanistic framing is NOT established, and the evidence points the other
way.** The audit traced the *training* path: `contact_distance_mat[contact_mask] =
torch.tensor([0, max_distance_threshold])` — in training **channel 0 is hard-coded
0.0 and channel 1 carries the distance**, for atom contacts too (`ContactAtomFeaturizer`
does not override `generate` or `_sample_contacts`), confirmed by the training
config (`contact_atom: {max_distance_range: ..., min_distance: -1}`). Since
`ConstraintEmbedder` **zero-initializes** every Linear, a bit-exact zero column
means that channel got zero gradient — i.e. was identically zero in training. That
predicts col0 dead and col1 trained, which is **exactly what the token-level
embedder shows** and the **opposite** of the atom embedder. So my argument that
"the mirror asymmetry rules out a transpose misreading" is **inverted**: the token
embedder is the one consistent with the training code. The atom embedder's trained
column is, in training semantics, a **max/contact-distance** channel, and this
source tree feeds the user's `min_distance` into it at inference. Therefore
*"read as ≥ 2.2"* and *"nothing was ever asked to stay under anything"* are
unsupported — and the entire "window vocabulary" was retracted on that basis.
Unresolved: the v0.5.0 training code is not on disk, so either the convention
changed between training and release, or inference and training disagree.

**What this does not touch.** The empirical ladder is immune, because
|transmitted − crystal| is the same number whether the scalar is a floor or a
ceiling. The verified artefact stands: `contact_atom_z_embedder`'s second weight
column is **bit-exact zero** (col0 L2 5.788846, col1 L2 0.000000), so one of the
two numbers a user supplies is discarded.

**Presentable, as measured:** restraint **content** changes the P4 phosphate error
— sham 2.437 vs wide 1.924 within seed 202, exact p = 2e-5, Holm-surviving; and
v2 vs wide at n=30 across three seeds, −0.261 Å, stratified p = 0.0012, all three
seeds the same sign — with the caveat that three seeds give no generalizing
interval.

**Bookkeeping errors also found:** the frame-free row **mixes seed sets** (the
quoted v2 1.057 / wide 1.197 are the *_pow* arms at seeds 303/404/505; seed-202
values are **0.936 / 1.085**, ordering intact), the "flat 0.1707–0.1724" fit-rmsd
range likewise brackets the pow arms and **excludes** actual seed-202 wide
(0.1667) and v2 (0.1642), and the **pepCα column cannot be reproduced under any
of five definitions** — evidence the table was assembled from more than one
computation. Superposition quality is genuinely flat (0.008 Å spread across all
arms) and the frame-free ordering genuinely holds, null ≈ free included.

---

# The constraint channel reads a lower bound only, and P4 error tracks how wrong it is

2026-12-12, **rewritten the same day after an independent audit invalidated the
framing.** Jobs 3672188 (seed 202) and 3672196 (seeds 303/404/505),
`protenix_base_constraint_v0.5.0`, 7DYN.

> **What this file claimed, why it was wrong, and how it was repaired.** It
> reported a 0.26 Å effect of restraint *content* "beyond the effect of merely
> having restraints present", using a `[2.0, 30.0]` arm as the presence-only
> control. **The checkpoint ignores `max_distance` entirely**, so that arm
> transmitted `min = 2.0` — content, not silence, and the experiment contained no
> presence-only control at all. Every measurement reproduced exactly; the
> interpretation did not survive. **A proper null was then run (job 3672277,
> `min = 0`) and the claim is now supported** — see the resolution section. The
> window vocabulary, the compliance analysis and both directional readings remain
> withdrawn.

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

## RESOLVED: the presence-only control (job 3672277)

The missing arm: the same three pairs with `min_distance = 0`, which embeds to
exactly zero (the pad for an unconstrained pair is `(0,0)`) while still naming
the same residues and so still re-tokenizing them. All arms seed 202, n=10:

| arm | transmitted \|min − crystal\| | tokens | P4 P error | pepCα |
|---|---:|---:|---:|---:|
| `free` (no restraints) | — | 404 | 2.725 ± 0.196 | 0.597 |
| **`null`** (min = 0) | — | **430** | **2.745 ± 0.342** | 0.638 |
| `sham` | 3.502 | 430 | 2.437 ± 0.257 | 0.675 |
| `wide` | 1.885 | 430 | 1.924 ± 0.152 | 0.544 |
| `v2` | 0.498 | 430 | **1.659 ± 0.487** | 0.567 |

- **`null` vs `free`: +0.020 Å, p = 0.879.** Statistically identical.
- `null` vs `wide`: **+0.821 Å, p < 0.0001**.
- `null` vs `v2`: **+1.086 Å, p < 0.0001**.

**Presence and tokenization alone buy nothing.** A restraint whose scalar embeds
to zero is indistinguishable from no restraint, even though it names the same
pairs and re-tokenizes the same three MHC residues. **So the entire effect is
transmitted content, and "content beyond mere presence" is now demonstrated by
the control the earlier version lacked.**

Two further things fall out:

- **The 404-vs-430 token confound is empirically inert.** It was a genuine design
  flaw in the retracted ladder (`RESULT_triangulation_works.md`), but 26 extra
  tokens move the phosphate by 0.020 Å at p = 0.88. The retraction still stands
  on its other grounds — a restraint named the wrong atom pair, and the ladder
  was not significant — but *this* plank of it turns out not to bite. Recorded so
  the confound is not over-weighted in future designs.
- **Even a badly wrong bound beats no bound.** `sham` transmits mins of
  6.2 / 7.97 / 7.99 against crystal 2.70 / 4.47 / 4.49 — wrong by 3.5 Å on
  average, and in the "too far apart" direction — yet scores 2.437 against the
  null's 2.745. So the channel extracts something useful from a scalar that is
  substantially wrong, and the dose-response rides on top of that.

**The ladder, complete:** no information 2.745 → wrong by 3.50 Å gives 2.437 →
wrong by 1.89 Å gives 1.924 → wrong by 0.50 Å gives 1.659. Monotone throughout.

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
