# RETRACTION: selection is not ruled out, and the failure is the opposite of what I reported

Saif's objection was correct on all three counts. This report corrects the two
that change conclusions.

## 1. "Selection is ruled out" — WITHDRAWN

The direction test asks whether `(phospho sample − unphospho sample)` points along
`(phospho crystal − unphospho crystal)`. **That statistic can read "absent" while
both target conformers sit in the two ensembles**, because a difference of two
arbitrarily paired samples need not align with the crystal difference, and because
its control — the maximum over within-state pairs — rises with ensemble diversity.
No conclusion about selection can be drawn from it. I drew one.

**The direct measurement: oracle RMSD from each record's samples to each crystal of
the pair**, both crystals placed in one common frame.

| pair | record | **own** | other | margin | n closer to own | |
|---|---|---:|---:|---:|---:|---|
| 3fqt/3fqu | 3fqt | 0.664 | 0.325 | −0.339 | 0/10 | closer to the **wrong** state |
| | **3fqu** | **0.348** | 0.703 | **+0.354** | 10/10 | recovers its own state |
| 4nny/4nnx | **4nny** | **0.398** | 0.930 | **+0.532** | 9/10 | recovers its own state |
| | **4nnx** | **0.557** | 0.864 | **+0.307** | 8/10 | recovers its own state |
| 4no0/4no2 | 4no0 | 1.709 | 0.649 | −1.060 | 0/10 | closer to the **wrong** state |
| | **4no2** | **0.565** | 1.808 | **+1.243** | 10/10 | recovers its own state |
| 7ciq/7cir | **7ciq** | 1.235 | 2.267 | **+1.032** | 10/10 | recovers its own state |
| | 7cir | 1.401 | 1.073 | −0.328 | 2/10 | closer to the **wrong** state |
| 7ciq/7dyn | 7ciq | 1.235 | 0.557 | −0.677 | 2/10 | closer to the **wrong** state |
| | **7dyn** | **0.517** | 1.044 | **+0.527** | 9/10 | recovers its own state |

**For our own target, the 7DYN ensemble reaches 0.517 Å of the 7DYN crystal, with
9 of 10 samples closer to 7DYN than to 7CIQ.** The conformer is not absent. It is
the single most direct refutation of what I reported, and it came from a test I
should have run first.

## 2. The failure is asymmetric, and it points the other way

In every pair with an asymmetry, it is the **unphosphorylated** member that fails,
and it fails by sitting closer to the **phosphorylated** crystal:

* 3fqt → 0.325 from the phospho crystal, 0.664 from its own
* 4no0 → 0.649 from the phospho crystal, 1.709 from its own
* 7ciq → 0.557 from 7DYN, 1.235 from its own, 2.267 from 7CIR

So the corrected statement is not *"the model cannot produce the phosphorylated
conformation."* It is closer to:

> **Boltz produces a phospho-like conformation irrespective of the input state.**
> The phosphorylated member usually recovers its own crystal; the unmodified
> member drifts toward the phosphorylated one.

That also explains the direction result rather than contradicting it. If both
ensembles sit near the *same* end of the crystal displacement vector, their
difference is small and randomly oriented — mean cosine near zero — while each
is individually close to one crystal. Both measurements are correct; only my
interpretation was wrong.

## 3. The ANM frame bug — real, fixed, conclusion unchanged

`obs` was expressed in record B's frame while `dr = H⁺f` came from a Hessian built
on record A's coordinates. I compared them across frames. Fixed by rotating the
predicted field by the superposition rotation — rotation only, since a
displacement field is a difference of positions and the translation cancels — with
a self-check that fails if the rotation is omitted, transposed or applied on the
wrong side.

Rerun: mean |cos| 0.170 / 0.208 / 0.133 / 0.296 against nulls 0.237 and
0.141–0.250. **Unchanged, for a specific reason: the bug affected the signal and
both nulls identically, since all three were unrotated, so the relative comparison
survived it.** The fix was still required and the earlier numbers should not be
cited.

## 4. The third objection, accepted and not yet acted on

Same seed is not matched noise when phosphorylation changes the atom count. The
phospho peptide carries four extra atoms (`P`, `O1P`, `O2P`, `O3P`), so an
identically seeded run consumes the RNG stream differently and the shared atoms do
not receive the same noise. Any paired-seed experiment must **explicitly couple**
the noise: draw it once for the atoms common to both states and draw the phosphate
atoms' noise separately. Noted as a requirement before that experiment runs.

## What stands and what does not

**Withdrawn:** that selection is ruled out; that the target conformers are absent
from the ensemble; that "only training remains."

**Stands:** the direction measurement itself, as a statement about the *difference*
field. The 11-pair benchmark. The crystal-form floor. The leaving-atom retraction.

**New and testable:** that the model applies a phospho-like conformation
unconditionally. Immediate check — compare each record's ensemble against *all*
crystals in the benchmark, not only its pair partner, to see whether predictions
cluster on a single conformation family rather than tracking their input.
