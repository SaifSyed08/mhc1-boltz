# The identity token alone decides whether the phosphate stays attached

2026-12-12. Replaces the retracted `RESULT_p4_two_dihedrals.md`. **Zero GPU** —
measured on structures already on disk, with `scripts/dihedrals.py`. Found by an
independent audit of that retracted report; the numbers below are my own
re-measurement, which reproduced the audit's.

## The result

`prune`, `treatment` and `sham` have **identical atom sets**. `const.py:364`
states it: *"The residue keeps its own atom list — only res_type changes between
arms."* `PARENT_TYPING_REF_ATOMS["SEP"]` is
`[N, CA, C, O, CB, OG, P, O1P, O2P, O3P]` in all three. The arms differ in
**exactly one variable**: the declared residue identity.

OG–P, the phosphoserine ester bond (7DYN, 20 samples per arm):

| arm | res_type | **P4 OG–P** | **P6 OG–P** | detached (>2.0 Å) |
|---|---|---:|---:|---:|
| *crystal* | — | *1.601 Å* | *1.602 Å* | — |
| `off` | UNK (22) | 1.533 ± 0.018 | 1.555 ± 0.021 | **0/20** |
| `prune` | UNK (22) | 1.543 ± 0.019 | 1.565 ± 0.024 | **0/20** |
| `treatment` | **SER** (17) | **3.970 ± 0.044** | **4.406 ± 0.415** | **20/20** |
| `sham` | **TRP** | **4.195 ± 0.226** | **4.351 ± 0.344** | **20/20** |

**Typing a phosphoserine as a standard residue tears its phosphate off.** Not a
rotation, not a distortion — the ester bond goes from 1.54 Å to ~4 Å, in every
sample, at both sites. With the atom set held identical, so the phosphate atoms
are present and simply end up unattached.

**It is not SER-specific.** `sham` types SEP as TRP and detaches it just as
completely (4.20 vs 3.97 Å). The mechanism is *"typed as any standard residue"*,
not *"inherits serine's geometry"*. Any SER-specific reasoning is wrong.

Mechanistically this is unsurprising in hindsight and that is the point: the
bond graph for a standard residue has no C–O–P ester, so once the token says
SER the model has no bond to form, even though the atoms are handed to it.

## It explains the placement damage, and reframes the patch

P4 phosphorus error tracks attachment, not any torsion:

| arm | OG–P | P4 phosphorus error |
|---|---:|---:|
| `prune` | 1.54 Å | **2.56 Å** |
| `off` | 1.53 Å | 3.05 Å |
| `treatment` | 3.97 Å | 5.22 Å |
| `sham` | 4.20 Å | 6.36 Å |

A phosphate 4 Å from its own OG cannot be in the right place.

**The patch trades a mainchain fix for a side-chain catastrophe.** These are
*different bonds* and both results stand:

- **backbone peptide C–N**: typing **fixes** it, 22/60 → 1/60
  (`RESULT_typing_four_arms.md`)
- **side-chain ester OG–P**: typing **breaks** it, 0/20 → 20/20 (here)

The audit read the second as contradicting the first; it does not. Typing
repairs the mainchain and destroys the side chain, which is why it looked good
on bond counts and bad on placement. **`prune` — the atom-set fix with identity
left UNK — is the only arm that gets both.**

## What this corrects

The retracted report called this an 86° rotation of χ2. It was a pseudo-torsion
computed through a 4 Å non-bond; `scripts/dihedrals.py:chi2_if_bonded()` now
returns `None` rather than a number when OG–P exceeds 2.0 Å, so the error cannot
recur silently. The suspiciously tight 0.8° spread was never confidence about a
torsion — a detached phosphate simply parks reproducibly.

## What else survives from the retracted report

- **P4 χ1 in `prune` is +37.1 ± 14.1° off the crystal**, unimodal, all 20 samples
  in the crystal's rotamer well (R = 0.970). Solid — but worth only **~0.7 Å** of
  the 2.56 Å error, because P lies just **1.56 Å** from the CA–CB axis so 37°
  sweeps 0.99 Å. Setting χ1 *and* χ2 to exact crystal values still leaves 1.82 Å.
- **The P4 backbone frame contributes ~1.59 Å** — more than both torsions
  combined. Cα distance (0.44 Å) is blind to frame *orientation*. "The backbone
  is never the problem" was false.
- P6 χ1 is **trimodal** (R = 0.41); 9/20 samples are rotamer *flips*, and the
  within-well error is +15.7° (n=11), not +39.3°. P4 and P6 are different
  failure modes and must not be pooled.

## Not claimed

- One record, one peptide, 20 samples per arm, one checkpoint.
- Why the token detaches the phosphate is inferred from the bond graph, not
  demonstrated; I have not traced the featurizer to show the bond is absent.
- Whether restoring the ester while keeping the typed identity would give both
  fixes is **untested**, and is the obvious next patch.
- Audited in the sense that this finding *came from* an audit; the replacement
  text itself has not been audited.
