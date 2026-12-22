# Why P6 moves when it gets phosphorylated: a direct atom-level clash test

2026-12-22. Answers the mechanism question directly, using only crystal TRUTH
structures (no Boltz samples, no ensemble selection) -- sidesteps everything negative
found in the OpenMM-ranking and literature-search work (`RESULT_openmm_energy_vs_rmsd.md`,
the ColabFold-cuda/Gibbs/MHC-Fine link checks): those all asked "can we select or explain
a *predicted* ensemble"; this asks "what does the *real* structure show", which is a much
easier, already-answerable question with tools already in hand.

## Background (established earlier, `mhc-boltz-project.md`)

Peptide RRFSRSPIRR: R1 R2 F3 **S4** R5 **S6** P7 I8 R9 R10. 7CIQ = unmodified. 7CIR =
P4 only (SEP4, Ser6 still plain SER). 7DYN = P4+P6 (SEP4, SEP6). Known: anchors agree
within 0.35 A across all three; P6 moves up to 6.8 A, and specifically tracks P6's *own*
phosphorylation state, not phosphorylation generally (P4-only, in 7CIR, doesn't move P6).
What was never tested: *why*, at the atom level.

## Method: transplant the real phosphate geometry, ask if it fits

Took 7CIR's own real SEP4 (P4 is phosphorylated in 7CIR too) and extracted the exact
local internal geometry of its phosphate group (P, O1P, O2P, O3P positions) in a frame
built from CA4-CB4-OG4. Applied that *same* local geometry, rigidly, to residue 6's own
CA6-CB6-OG6 frame in each structure -- i.e. "if this peptide's backbone/sidechain stayed
exactly where the real crystal places it, and residue 6 got the same real phosphate
group residue 4 already has, would it fit?" This uses only real, observed covalent
geometry (never invented bond lengths/angles), rigidly relocated.

**Sanity check first** (validates the method before trusting it): applying 7DYN's own P4
geometry onto 7DYN's own residue-6 frame should land close to 7DYN's *real* P6 phosphate
(same molecule, same fold). It does for the atom that matters most for a clash test -- P
itself lands 0.21 A from its real position (P-OG is directly along the local frame's own
axis, so this is close to exact) -- while the three terminal oxygens land 1.5-2.9 A off
(the group's free rotation around the OG-P bond isn't fully fixed by this construction,
so an exact oxygen-by-oxygen match isn't expected). Good enough to trust the *footprint*
of the transplanted group, not its precise rotamer.

## Result: the hypothetical phosphate does NOT fit in either un-shifted backbone

| structure (residue-6 state, backbone as deposited) | min dist to rest of structure | contacts <2.5 A | contacts <3.0 A | closest clash |
|---|---|---|---|---|
| 7CIQ, hypothetical SEP6 on the fully unmodified backbone | **2.098 A** | 3 | 6 | chain-0 **LYS69 NZ** |
| 7CIR, hypothetical SEP6 on the P4-only backbone | **1.725 A** | 4 | 13 | chain-0 **ILE65 CG2** |
| 7DYN, REAL SEP6, backbone as it actually deposited (moved) | **5.294 A** | 0 | 0 | chain-2 PRO382 CD (just a distant neighbor) |
| (for scale) 7CIR's real, unmodified Ser6 OG alone, no phosphate | 2.786 A | 0 | 1 | chain-2 PHE378 O |
| (for scale) 7CIQ's real, unmodified Ser6 OG alone, no phosphate | 3.530 A | 0 | 0 | chain-0 PHE CD2 |

Both un-shifted backbones -- fully unmodified (7CIQ) and P4-only (7CIR) -- put the
hypothetical phosphate group into severe steric overlap (sub-2.5 A heavy-atom contacts;
real covalent single-bond lengths are ~1.3-1.5 A, so 1.7-2.1 A between *non-bonded* heavy
atoms is a genuine, large clash, not a borderline call). The real, experimentally
deposited structure that actually carries the P6 phosphate (7DYN) clears everything by
5.3 A -- no contact closer than 3.0 A at all. The peptide backbone's 6.8 A shift at P6
isn't incidental: **it's the only way the phosphate can exist there without crashing into
the groove floor.**

Even the *un-phosphorylated* hydroxyl alone is already tight in this pocket (2.8-3.5 A,
tighter in 7CIR than 7CIQ -- P4's own phosphate appears to tighten packing nearby even
though it doesn't itself displace P6's backbone, consistent with "anchors agree within
0.35 A" at the Calpha level while still perturbing local side-chain packing). Going from
a bare hydroxyl to a bulky, doubly-negative phosphate group in that same slot is what
turns a tolerable fit into an impossible one.

## Bottom line

**Direct, physical, atom-level answer**: P6 moves because its own phosphate group cannot
physically coexist with the groove floor (specifically ILE65 / near LYS69, both on the
MHC heavy chain) at the backbone position the peptide uses when P6 is unmodified. This
is a real steric incompatibility, not a subtle energetic preference -- the clash is large
(1.7-2.1 A between heavy atoms that should be >3 A apart) and appears identically whether
the rest of the peptide is otherwise unmodified (7CIQ) or already carries the P4
phosphate (7CIR). The peptide's only way to accommodate a P6 phosphate is to move P6 away
from the groove floor, which is exactly the 6.8 A shift already observed crystallographically.

This is the piece Gibbs, ColabFold-cuda, and the OpenMM energy-ranking test could not
supply (all three were no-go or null for this question, see their respective
write-ups) -- not because the physics is unreachable, but because all three were aimed at
*scoring or generating Boltz's noisy predicted ensemble*. The actual mechanism was sitting
in the crystal structures already on disk, and needed only a geometric clash test, not a
new model or a new tool.

## Caveats

- Tested one family (RRFSRSPIRR), one residue (P6), against one donor geometry (P4's own
  phosphate, same molecule). Not yet checked against the EPRSPSHSM or GLLGSPVRA families,
  where phosphorylation's effect on conformation is weaker or (per `mhc-boltz-project.md`)
  family-dependent and sometimes near-zero -- this method would be a natural next check
  there: if the equivalent pocket is already roomy in a family where phosphorylation
  *doesn't* move the peptide, that would be strong converging evidence for "room in the
  pocket" as the general explanatory variable.
- The transplanted oxygens' exact rotamer is uncertain (1.5-2.9 A from the sanity check);
  a different OG-P rotation could shift which specific atom clashes first, but not enough
  to turn a 1.7-2.1 A multi-contact overlap into a non-clash -- that would need several A
  of slack that simple bond rotation around one axis doesn't supply.
- This explains the *driving force* (why P6 must move), not the exact magnitude or
  direction of its 6.8 A shift -- that's a separate question about where the backbone
  actually goes once freed from this constraint.
