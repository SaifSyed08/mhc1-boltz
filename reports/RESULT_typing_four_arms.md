# Four typing arms: what the atom set does, what typing does, and what *correct* typing does

Supersedes the conclusion of `RESULT_typing_arms.md`, which had only three arms and drew a headline the fourth arm reframes. Jobs 3666139/40/41 and **3666774** (prune), `pre` checkpoint, `--no_potentials`, 20 samples per arm per sequence, pooled over the three phosphorylated sequences (sep4, sep4_sep6, tpo4) = 60 samples per arm.

The four arms differ in exactly one thing each, which is what makes the decomposition readable:

| arm | leaving atoms | `res_type` | `is_standard` | emulates |
| --- | --- | --- | --- | --- |
| `off` | **kept** | `UNK` | False | Boltz v1.0.0, our pin |
| `prune` | dropped | `UNK` | False | **Boltz v2.2.1, current main** |
| `treatment` | dropped | parent (`SER`/`THR`) | True | the proposed change |
| `sham` | dropped | wrong (`TRP`) | True | the negative control |

## The result

| | `off` | `prune` | `treatment` | `sham` |
| --- | ---: | ---: | ---: | ---: |
| broken peptide bond (C–N) | 41/60 | **22/60** | **1/60** | 1/60 |
| internal OXT | 60/60 | 0/60 | 0/60 | 0/60 |
| CA–C stretched past 1.70 Å | 59/60 | 1/60 | 0/60 | 0/60 |
| heavy-atom clashes | 2/60 | 0/60 | 0/60 | **24/60** |

Three separate effects, each isolated by one comparison:

**1. `off` → `prune`: the atom set alone.** Internal OXT 60/60 → 0/60, CA–C 59/60 → 1/60. The backbone geometry pathology is *entirely* the leaving atoms, which is upstream issue #94 (PR #93, merged 2025-05-09). Those findings stay withdrawn and must not be presented.

**2. `prune` → `treatment`: typing, with the atom set held fixed.** Broken peptide bonds **22/60 → 1/60**. This is the load-bearing comparison, because `prune` is what current Boltz does: leaving atoms dropped, residue still typed `UNK`. **So a residual defect survives upstream's fix, and typing the residue removes it.** That is the one claim here that is not scoped to our pinned v1.0.0.

**3. `treatment` vs `sham`: whether the parent is *correct*.** Clashes 0/60 vs 24/60 (worst overlap 1.28 Å), with C–N identical at 1/60 and atom lists byte-identical. So typing a modified residue as the *wrong* standard residue is actively harmful in a way `UNK` is not.

## What this reframes

`RESULT_typing_arms.md` led with 24/60 sham vs 0/60 treatment as the identity signal. **That framing is wrong against current upstream**, because `prune` is also 0/60 on clashes. The clash result shows *wrong* identity is harmful; it does not show *correct* identity beats what Boltz ships today. Against v2.2.1 the clash comparison is a tie at zero.

The claim that does survive the version bump is the peptide bond: 22/60 → 1/60.

## Two limits, both real

**The C–N gain is not about picking the right parent.** `sham` also reaches 1/60. So the improvement comes from the residue being typed as a *standard* residue at all — `is_standard=True`, which in this release simultaneously switches tokenization to residue level and enables frames — not from choosing `SER` over `TRP`. Parent-correctness is a **safety requirement** (otherwise 24/60 clashes), not an additional gain. In Boltz-1 `is_standard` gates identity and tokenization granularity together and they cannot be separated in this release, so this experiment cannot attribute the C–N gain to identity alone.

**The residual defect is concentrated in one sequence.** Of the 22 broken bonds in `prune`, **19 are the doubly-phosphorylated peptide** (sep4_sep6, 19/20); the singly-modified arms contribute 2/20 (sep4) and 1/20 (tpo4), i.e. 3/40. Each arm holds one sequence across its 20 samples, so this is n=1 sequence per cell. The effect is real and large where it appears, but "22/60" should be read as "almost always in the double, occasionally in the singles," not as a uniform 37%.

## What would strengthen it

1. **More sequences**, so the doubly-modified result is not one peptide. This is the single biggest weakness.
2. **Run the arms on v2.2.1 directly** rather than emulating it with `prune` on patched v1.0.0. The emulation is faithful on the two axes that matter (atoms dropped, residue `UNK`), but it is an emulation.
3. **Separate identity from granularity**, which needs a patch that sets `res_type` without flipping `is_standard`. Not possible in v1.0.0 as shipped; worth checking whether v2.2.1's tokenizer allows it, since it already tokenizes modified residues at residue level and sets `modified=True`.
