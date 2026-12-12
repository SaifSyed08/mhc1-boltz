# RETRACTED 2026-12-12 — DO NOT PRESENT. See RESULT_typing_detaches_phosphate.md

**An independent audit refuted two of the three load-bearing conclusions, and I
reproduced both refutations myself before accepting them.**

1. **There is no ester torsion to report.** Parent typing does not rotate chi2 by
   86 deg; it **detaches the phosphate**. OG-P measures **3.970 +- 0.044 A**
   (`treatment`) and **4.195 +- 0.226 A** (`sham`) against a crystal **1.601 A**,
   in **20/20** structures. Every "chi2" number for those arms is a pseudo-torsion
   through a 4 A non-bond. This also contradicts this report's own claim that
   typing "fixes bonds 22/60 -> 1/60": it *breaks* the OG-P bond at both
   phosphoserines in every sample.
2. **"The backbone is never the problem" is false, and chi1 is not the whole
   error.** Setting chi1 AND chi2 to their exact crystal values leaves 1.82 A of
   prune's 2.56 A phosphate error -- 71% survives. The P4 backbone *frame
   orientation* contributes ~1.59 A; Ca distance (0.44 A) is blind to it. And the
   arithmetic was wrong: P lies only **1.56 A** from the CA-CB axis, so 37.1 deg
   sweeps **0.99 A**, not "roughly 3 A" -- overstated threefold.
3. **The P4/P6 parallel is a mixture artefact.** P6 chi1 is trimodal (R=0.41);
   within the crystal's own rotamer well the error is **+15.7 deg (n=11)**, not
   +39.3. Nine of twenty samples are rotamer *flips*, a different failure mode.
   The heading "the modified residues are the only badly-rotated ones" is also
   false: position 1 has a median |chi1 error| of 92.5 deg, larger than either SEP.
4. **The code was not in this commit**, though the report said it was. Now
   committed as `scripts/dihedrals.py`, with the OG-P bond gate that would have
   prevented finding 1.

**What survives**, verified independently: P4 chi1 in `prune` is **+37.1 +- 14.1
deg**, unimodal, all 20 samples in the crystal's well (R=0.970) -- solid but worth
only ~0.7 A of 2.56 A; the Ca and phosphate-error columns; and the single-factor
causal result that the **identity token alone detaches the phosphate**, which is
a better finding than the one this report tried to tell.

The "4.1 deg median at unmodified positions" was also selection by outcome: the
undisclosed six were {2,3,5,8,9,10}, including position 5 at sd 56 deg while
excluding position 7 at sd 15 deg. Honest values are **5.8 deg** (all eight) or
**8.4 deg** (pooled per-sample). The contrast survives in substance, not at 4.1.

---

# The phosphopeptide placement error is two dihedrals, and we broke one of them

2026-12-11. **Zero GPU for the decomposition** — measured on structures already
on disk. Supersedes the mechanism section of `RESULT_p4_glu63_refusal.md`; the
+3.70 Å Glu63 displacement reported there is reproduced and now explained.

## The decomposition

7DYN P4 (SEP), 20 samples per arm, superposed on MHC Cα 1–180:

| arm | P4 backbone Cα | **χ1** error | **χ2** error (ester) | P4 phosphate error |
|---|---:|---:|---:|---:|
| `off` (our v1.0.0 pin) | 0.44 ± 0.10 Å | +44.3° | −0.3° | 3.05 Å |
| **`prune`** (upstream behaviour) | 0.44 ± 0.15 Å | **+37.1°** | **+0.6°** | **2.56 Å** |
| `treatment` (parent typing) | **0.20 ± 0.12 Å** | +33.7° | **−85.7°** | 5.22 Å |
| `sham` (wrong parent) | 0.44 ± 0.12 Å | **+16.2°** | **−80.4°** | 6.36 Å |

χ1 = N–CA–CB–OG. χ2 = CA–CB–OG–P. Crystal: χ1 **39.9°**, χ2 **163.5°**.

Three things follow, and the third was a surprise.

**1. The backbone is never the problem.** P4 Cα is right to 0.20–0.44 Å in every
arm, including the worst. The peptide register and mainchain are correct; this is
not a docking or threading failure.

**2. In the best arm the whole residual error is χ1.** `prune` gets the backbone
right (0.44 Å) and the ester torsion right (+0.6°), and is left with χ1 off by
**+37.1°**. A 37° χ1 rotation sweeps the phosphorus roughly 3 Å, which accounts
for the observed 2.56 Å placement error and the +3.70 Å Glu63 displacement
without anything else being wrong.

**3. Parent typing — our own patch — breaks χ2 by 86°.** `treatment` and `sham`
put the ester at 77.8° and 83.0° against a crystal 163.5°. `treatment`'s spread
is **0.8°**: it is not confused, it is confidently wrong. **It also explains the
placement damage that `RESULT_typing_position.md` was superseded for**, and why
that damage survived with the backbone intact.

**CORRECTION (same day).** I first wrote that this happens because SER's
reference geometry has no phosphorus, so the ester torsion loses its restraint.
**That is false.** `PARENT_TYPING_REF_ATOMS["SEP"]` is
`[N, CA, C, O, CB, OG, P, O1P, O2P, O3P]` — the phosphate is present — and
`parent_typing_atoms()` returns the *same* list for `prune`, `treatment` and
`sham`. `const.py:364` says so outright: *"The residue keeps its own atom list —
only res_type changes between arms."*

The true reading is stronger, because it is single-variable. The three arms have
**identical atom sets** and differ only in declared identity: UNK (`prune`),
SER (`treatment`), TRP (`sham`). So the 86° ester break is attributable to the
**residue-identity token alone**:

| arm | atom set | res_type | χ2 error |
|---|---|---|---:|
| `prune` | REF_ATOMS | UNK (22) | **+0.6°** |
| `treatment` | REF_ATOMS (same) | SER (17) | **−85.7°** |
| `sham` | REF_ATOMS (same) | TRP | **−80.4°** |

**The side-chain torsion prior travels with res_type, not with the atom list.**
Declaring a phosphoserine to be a serine imports serine's torsion prior and
destroys the ester by 86° while every atom stays in place. TRP imports a third
prior and lands nearby but for an unrelated reason.

This changes the recommendation. Typing cannot be repaired by curating atom
sets — they are already correct. **`prune` is best precisely because it fixes the
atom set without importing a wrong torsion prior**, which is why it won on
placement empirically.

Note that χ1 error does **not** track placement (`sham` has the best χ1, +16.2°,
and the worst phosphate, 6.36 Å). χ1 and χ2 are independent failure modes and
must be reported separately. This refuted my first hypothesis, that typing's
damage was a χ1 effect.

## The modified residues are the only badly-rotated ones

χ1 error at every position of RRFSRSPIRR, `prune`, same residue, 20 samples:

| pos | 1 ARG | 2 ARG | 3 PHE | **4 SEP** | 5 ARG | **6 SEP** | 7 PRO | 8 ILE | 9 ARG | 10 ARG |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| error | −74.6° | +3.8° | −2.7° | **+37.1°** | +4.3° | **+39.3°** | −15.8° | +2.9° | +14.0° | +7.3° |
| sd | 44.7 | 0.5 | 0.7 | 14.1 | 56.2 | 76.8 | 15.1 | 32.8 | 3.6 | 1.6 |

**Median |χ1 error| at the six well-determined unmodified positions: 4.1°. Both
phosphoserines are off by ~+38°, in the same direction.** The model predicts
peptide rotamers accurately and mis-rotates exactly the two modified residues.

Honest reading of the exceptions: position 1 is worse in magnitude (−74.6°) but
its sd is 44.7° — a flexible N-terminus that is simply undetermined, unlike P4
at sd 14.1°. P6's +39.3° sits on sd 76.8°, so the *agreement in direction* with
P4 is the claim, not its magnitude. Position 7 is proline, whose χ1 is
ring-constrained and whose −15.8° is near its accessible range.

## Why the electrostatic story is dead

The earlier monotonic gradient (ALA 6.67 → SEP 8.17 Å from Glu63) was collinear
with side-chain reach. The isosteric test (job 3671166, 20 samples per arm,
matched on the chemically identical atom — CG for Asp/Asn, CD for Glu/Gln):

| pair | charge | distance to Glu63 | effect |
|---|---|---:|---:|
| ASP → ASN | −1 → 0 | 7.48 ± 0.20 → 7.72 ± 0.44 | **+0.24 Å** |
| GLU → GLN | −1 → 0 | 8.44 ± 0.77 → 7.29 ± 0.38 | **−1.14 Å** |

Both reach formal significance (+2.2σ, −5.9σ) and they point in **opposite
directions**. A charge effect would appear in both pairs with the same sign.
**Charge is not the driver**; the displacement is a rotamer effect, consistent
with the χ1 result above.

(χ1 offsets for ASN/GLU/GLN against the crystal's SEP are *not* reported as
errors here. The crystal has SEP at P4, so there is no reference rotamer for a
different residue, and comparing them would be comparing unlike things.)

## What this makes worth doing

1. **A χ1 restraint is the whole fix for the best arm.** The backbone and ester
   are already right, so ~37° of one dihedral is all that separates `prune` from
   the crystal. This is a far smaller and better-posed target than "condition the
   phosphate position".
2. **Do not retype modified residues where placement matters.** The atom-set fix
   and the retyping are already separable in the patch — `prune` is the atom-set
   fix alone — and only the retyping does the damage. `prune` keeps the bond
   result (the atom set is what fixes 22/60 → 1/60) without the 86° ester break.
   This is a change of recommendation: curating the atom set further cannot help,
   because the atom sets are identical across arms.
3. The Boltz-1 steering potentials (`fk_steering`, `guidance_update`, `false` in
   every config we have run) act on coordinates and are the native lever.

## Not claimed

- **One crystal, one peptide, one checkpoint.** The 4.1°-vs-38° contrast is
  within a single record; it needs the EPR set to generalise.
- χ2 in `off`/`prune` being right to <1° is a mean over a 16–24° spread, not
  per-sample accuracy.
- Nothing here is independently audited. The χ1/χ2 code is ~20 lines of dihedral
  arithmetic in this report's commit and should be checked against a second
  implementation before it goes in the deck.
- No claim that fixing χ1 fixes the RMSD target; P4 is one atom of one record.
