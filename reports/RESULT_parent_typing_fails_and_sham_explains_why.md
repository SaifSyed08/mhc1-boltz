# Parent typing fails: it damages chemistry exactly as much as the WRONG residue does

**Status 2026-12-13: job 3675845, 3 arms x 21 records x 50 samples, matched noise.
Not audited. Nothing sent to Ernest or Dima.**

## Verdict

> **`atom_parent_typing` as designed does not fix the problem and should not be
> pursued in this form.** It trips two of the four failure conditions written into
> `scripts/ls6_typing.slurm` before the data existed. The `sham` arm (every
> modified residue typed TRP) is as damaged as `parent` (typed SER/THR/TYR), so
> chemical identity is not what is causing the damage.

Run integrity, checked: 21 record dirs and 50 samples in every arm; the
atom-parent switch demonstrably changes the computation (11 records differ,
10 are bit-identical, and the 10 identical ones are exactly the records with no
modified residue); the guard accepted the sixth patch state by name.

## Axis 1 — chemistry (the decisive axis)

| arm | samples intact | touching bonds out of 1.20-1.45 A | max bond | distant | control |
|---|---:|---:|---:|---:|---:|
| `off` (upstream, UNK) | 554 / 1050 | 33.3% | 1.696 A | 4.3% | 4.0% |
| `parent` (SER/THR/TYR) | **364** / 1050 | **70.0%** | 3.884 A | 7.0% | 4.0% |
| `sham` (TRP) | **365** / 1050 | **65.9%** | 2.379 A | 7.4% | 4.0% |

Paired by record, all three arms: 11/11 records worse at the modified site, 0
better, p = 0.0010 (the floor for n = 11). The unmodified-record control column is
**identical across all three arms (167/4200)**, so the effect is confined to typed
residues and is not a global perturbation.

**`parent` vs `sham`: 364 vs 365 intact.** Right residue and wrong residue are
indistinguishable on the axis that has the cleanest null. What both do that `off`
does not is label the ten atom tokens of one residue with a *standard* type.

`parent` has the more extreme bonds (max 3.884 A vs 2.379 A, mean 1.427 vs 1.323),
so a small identity-specific component is possible, but I have not tested it and
the intact counts say it is not the main effect.

## Axis 2 — conformation (ungated, because gating leaves almost no pairs)

Fraction of the crystal displacement recovered, mean over 50 samples:

| pair | seen | `off` | `parent` | `sham` |
|---|---|---:|---:|---:|
| 4nny/4nnx | train | 0.528 | 0.485 | 0.497 |
| 4no0/4no2 | train | 0.079 | 0.169 | -0.054 |
| 7ciq/7dyn | post | 0.085 | 0.046 | 0.106 |
| 7ciq/7cir | post | 0.071 | -0.002 | 0.175 |
| 3fqt/3fqu | train | 0.034 | -0.090 | 0.331 |

* `parent` does **not** beat `off` on either post-cutoff pair, and `sham` is at
  least as good as `parent` on both. A wrong-identity arm outperforming the
  right-identity arm is the signature of an artifact, not of chemistry being read.
* **Controls are not quiet under `parent`.** 3fqw/3fqx moves +0.306 (`off` +0.098)
  and 5iek/5ieh -0.072 at p < 0.0001 (`off` -0.004). Specificity ratio:
  `off` 1.90x, `parent` 1.73x, `sham` 1.69x — typing makes it slightly worse.
* The gated tables in the job log are almost empty: the scorer refused most pairs
  for having fewer than 2 samples valid in both members (0 of 50 for most, 1 of 50
  for 7ciq/7dyn). I did not attribute those refusals to a specific arm, so this
  says only that gating leaves too few pairs to score, which is the chemistry
  result seen from the conformational side.
* With 50 samples and matched noise the paired SE is tiny, so p-values are near
  zero even for controls moving by 0.03 A. **Significance is the wrong criterion
  in this design; effect size against the control pairs is the right one.**

### A change to the baseline worth recording
The old unkeyed 10-sample baseline for 7ciq/7dyn was 0.4% recovered (p = 0.75).
Matched-noise `off` at 50 samples gives **8.5%, 39/50 samples positive, p = 0.0001**,
and 7ciq/7cir gives 7.1%. Small, but not zero: the phosphate does push the peptide
the right way even upstream, and the earlier "nothing" was partly a noise floor.
Caveat, and it is a large one: ungated, and 7ciq/7dyn has ~0 valid sample pairs.

## Pre-registered failure conditions, scored

| condition (written before the data) | result |
|---|---|
| `sham` matching `parent` on chemistry | **FIRED** (364 vs 365) |
| `parent` lowers touching rate but raises distant/control | raises distant (4.3 to 7.0%), touching also up; control unchanged |
| controls start moving under `parent` | **FIRED** (3fqw/3fqx, 5iek/5ieh) |
| fewer than 21 records / 50 samples | not fired |

## What this does and does not establish

* **Established:** typing the per-atom tokens of a modified residue with any
  standard residue type roughly doubles the covalent-bond violation rate at that
  residue, independent of which type.
* **Not established:** *why.* Candidates, none tested: ten tokens now carry a
  standard-residue identity at a single sequence position, so the token-level
  pair/profile machinery sees ten residues where there is one; or a standard
  `res_type` conflicts with atom-level features that were learned alongside UNK.
* **My earlier corrected prediction was wrong in direction.** I wrote that typing
  should leave the bond-violation rate "essentially unchanged". It raised it ~2x.
  The mechanism account in `RESULT_three_defects_and_the_frame_fix.md` explained
  why typing could not *help* chemistry; it never considered that typing could
  *hurt*, which is the thing the sham arm was there to catch.

## Next, cheapest first
1. **One-token-per-residue arm (`anchor`).** Type only the CA atom token as the
   parent and leave the other nine UNK. Tests "ten standard tokens at one
   position" directly. The `shared` arm does not (it still types six tokens).
   A parameter-free patch-script variant; needs its own sham.
2. **Stop treating the tokenizer as the lever.** The matched-noise baseline shows
   the phosphate already moves the peptide the right way (8.5%). A lever that
   amplifies that existing signal at inference, rather than changing how the
   residue is represented, avoids touching the thing that just proved fragile.
3. **Resolve the unexplained chemistry defect first.** 30% vs 5% at modified
   bonds exists in `off` with nothing patched, has no established mechanism, and
   makes every conformational statement here conditional on geometry that is not
   molecular. Any intervention evaluated on top of it inherits that.

## Limits
Conformational columns are ungated. 50 samples gives ~15 valid pairs only if
pair survival is ~30%; per-sample survival under typing is 35% (364/1050), so
survival of a pair needing both members is roughly 12%, about 6 pairs, too few
for the gated comparison. Single seed (20261208). One modification type dominates (SEP).
