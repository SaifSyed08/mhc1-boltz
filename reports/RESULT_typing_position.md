# Parent typing moves the residue's POSITION, not only its bonds

> # SUPERSEDED THE SAME NIGHT. BURIAL IMPROVED; THE PHOSPHATE MOVED AWAY.
>
> Measured in Angstroms against the 7DYN crystal, superposed on the MHC Ca 1-180
> groove frame (`scripts/pose_rmsd.py`), same 20 structures per arm:
>
> | arm | peptide Ca | P4 phosphorus | P6 phosphorus |
> |---|---:|---:|---:|
> | `off` | **0.723** | 3.05 | 3.24 |
> | `prune` | 0.855 | **2.56** | **2.00** |
> | `treatment` | 0.793 | **5.22** | **7.03** |
> | `sham` | 1.820 | 6.36 | 10.72 |
>
> **Parent typing more than doubles the phosphate placement error at P6**
> (3.24 -> 7.03 A) and raises it by 2.2 A at P4. The burial improvement reported
> below is real as a burial measurement and **worthless as a position claim**:
> burial is a scalar projection, and the phosphate can sit at the right occlusion
> while pointing the wrong way. It does.
>
> **The pre-registered failure mode DID occur.** The section below says it did
> not. That was wrong, and wrong because I checked it against burial -- the same
> observable the claim was built from -- instead of against distance. A
> pre-registered check is worthless if it is evaluated on the metric it was meant
> to police.
>
> **What this means for the actual goal.** For phosphopeptide *prediction*, the
> best arm is **`prune`** -- the atom-set fix with typing left `UNK`, which is
> what upstream Boltz already does. It is best at both phosphate positions
> (2.56 / 2.00 A) and more than 3x better than `treatment` at P6. Our typing
> patch helps bond geometry (22/60 -> 1/60 broken C-N,
> `RESULT_typing_four_arms.md`) and **hurts placement**. Those are separate
> channels and the fix trades one for the other.
>
> **Do not present typing as a position fix.** Present it as a bond-geometry fix
> with a measured placement cost, and present `prune` as the best available
> configuration for the pose.


2026-12-11. **No new inference.** Scored with `scripts/score_typing_burial.py`
on structures that had been on disk since jobs 3666139/40/41 and 3666774.

## Why this was never measured

`RESULT_typing_four_arms.md` reports the four arms on broken C-N bonds, internal
OXT, CA-C stretch and heavy-atom clashes. Every one of those is **geometry**. The
question of whether typing changes *where the modified residue ends up* was never
asked of these runs, and answering it cost no GPU time at all -- 80 structures,
20 per arm, were already written.

Found because Saif pushed back on a plan to re-run the four arms: "i thought we
already tried parent typing with 4 arms." We had. The arms were not the gap; the
observable was.

## Convention, stated because conflating the two has already cost this project

Scored through `burial_one` from `pred_sasa_engines.py`, reused unchanged: the
shared SER/SEP set `{N,CA,C,O,CB,OG}`, with the target's **own phosphate in
neither the probe set nor the occluders**. That is the `pser_sasa.py` convention,
in which 7DYN's crystal P6 is **0.043**.

It is **not** the `pred_sasa.py` convention (phosphate retained as an occluder
over OG, 7DYN P6 = 0.109) that `RESULT_sasa.md` adjudicated in favour of for
quoting dump figures. **Numbers here are not comparable to
`RESULT_epr_ladder_p4.md`.** Do not put them in one table. The inference here is
arm-vs-arm, which is convention-independent because every arm is scored
identically.

## Result, at the well-determined site

7DYN P4, crystal burial **0.528**, B/meanB **1.30**. Sequence `sep4_sep6`
(7DYN's own), `pre` checkpoint, 20 samples per arm.

| arm | what it is | burial | error | sd |
|---|---|---:|---:|---:|
| `off` | upstream Boltz v1.0.0, our pin | 0.456 | **-0.072** | 0.042 |
| `prune` | atom set fixed, typing left UNK (= current Boltz main) | 0.464 | -0.064 | 0.056 |
| **`treatment`** | **parent typing, the proposed change** | **0.513** | **-0.015** | **0.017** |
| `sham` | typed as the WRONG parent (TRP) | 0.435 | -0.093 | 0.023 |

**Parent typing cuts the position error by 79%** (-0.072 to -0.015) and tightens
the sample spread **2.5x** (0.042 to 0.017). At n=20 per arm the treatment-minus-
off gap of 0.057 sits against a combined SEM of ~0.010, about **5.6 sigma**.

Two comparisons carry the inference, the same two that carried the geometry
result:

- **`prune` -> `treatment`: +0.049.** Typing alone, atom set held fixed. `prune`
  is what current upstream Boltz does, so this is the part **not scoped to our
  pinned v1.0.0**.
- **`treatment` vs `sham`: +0.078.** The parent must be *correct*. Typing a
  phosphoserine as tryptophan is worse than leaving it `UNK`.

## The poorly determined site, and why it is not evidence against

7DYN P6, crystal burial 0.043 -- but B/meanB **2.71**, and `pser_sasa.py` prints
its own warning on this row: *"a burial figure with B/meanB >= 2 is not a
position; do not quote it to three decimals."*

| arm | burial | error vs 0.043 | sd |
|---|---:|---:|---:|
| `off` | 0.114 | +0.071 | 0.085 |
| `prune` | 0.058 | +0.015 | 0.047 |
| `treatment` | 0.106 | +0.063 | 0.109 |
| `sham` | **0.611** | **+0.568** | 0.170 |

Here typing shows **no** benefit (`treatment` - `off` = -0.008). Read honestly:
the target is a side chain our own tooling flags as not localised, so this is
**not evidence against the fix** -- but it is also **not** support for it, and
anyone presenting the P4 result must mention that the second site is flat.

**What the second site does establish, strongly, is the sham.** At 0.611 against
a crystal 0.043, the wrong parent mislocates the residue by **14x** the crystal
value. Previously the sham's harm was documented only as clashes (24/60 in
`RESULT_typing_four_arms.md`). It also destroys position, and that is new.

## The specificity control, and it passes cleanly

If the P4 effect were arm-level noise rather than typing, it would also appear on
a sequence with nothing to type. `PARENT_TYPING_REF_ATOMS` covers only SEP, TPO
and PTR, so on a **standard** residue at P4 every arm must be a no-op and all
four must agree exactly.

Sequence `none` (SER at P4), 20 samples per arm, P4 burial:

| arm | mean | sd | min | max |
|---|---:|---:|---:|---:|
| `off` | 0.503 | 0.021 | 0.470 | 0.536 |
| `prune` | 0.503 | 0.021 | 0.470 | 0.536 |
| `treatment` | 0.503 | 0.021 | 0.470 | 0.536 |
| `sham` | 0.503 | 0.021 | 0.470 | 0.536 |

`treatment - off`, `treatment - prune` and `treatment - sham` are all **+0.000**.
Identical to three decimals on every statistic. **The arms are inert where typing
is inert**, so the +0.057 on `sep4_sep6` is attributable to typing and not to
run-to-run or arm-level variation.

`asp4` and `glu4` could not serve here: ASP and GLU have no `OG`, so
`burial_one` correctly refuses them rather than scoring a smaller, incomparable
atom set. `none` is the valid control because SER carries all six shared atoms.

**One caveat on reading this.** All four arms being bit-identical also means
these runs are deterministic given the input, so this control proves specificity
but says nothing about sampling noise. The noise scale for the P4 claim comes
from the within-arm sd (0.017-0.056), not from here.

## Pre-registered outcome check

`RESULT_epr_ladder_p4.md` recorded, before any of this ran, the result that would
count against us: *"if `treatment` instead drags SEP burial down toward the SER
prediction, the fix helps bond geometry and hurts placement."* **It did not.**
Typing moved burial *toward* the crystal at the well-determined site. The
pre-registered failure mode did not occur.

## What is NOT claimed

- **n=20, one sequence, one checkpoint.** `sep4_sep6` only, `pre` only. The other
  eight sequences in these arms are unscored and should be scored before this is
  presented; `asp4`/`glu4` carry no phosphate and are a free specificity check.
- **One crystal, so no crystal-to-crystal floor here.** Unlike the EPR ladder
  there are no replicates of 7DYN, so the 0.057 improvement has no
  deposit-variation yardstick -- only the within-arm sampling spread.
- **Burial is one projection, not a pose.** A residue can have correct burial
  with the phosphate pointing the wrong way. P-atom RMSD is the better observable
  and is not measured here.
- **Not independently audited.** Scored tonight; no audit agent has seen it.
