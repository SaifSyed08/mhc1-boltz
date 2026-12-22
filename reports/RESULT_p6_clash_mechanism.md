# Why P6 moves when it gets phosphorylated: a direct atom-level clash test

**Audited 2026-12-22 by an independent agent (standing rule: a self-audit does not
count) — verdict CONFIRMED, with two real corrections folded in below**: the core
"no room for the phosphate here" finding holds up, and is now stronger than first
reported (see the rotamer-sweep addition). What does NOT hold up as originally stated:
naming ILE65/LYS69 as *the* clash partner — that's rotamer-dependent and sometimes
lands on the peptide's own side chains instead; softened throughout. The audit also
caught two bugs, now fixed: the script couldn't actually regenerate its own 7CIQ row
(wrong arm, silently failed) — fixed and reproduces end to end; and the "7CIQ real Ser6
OG alone" row below had a transcription error (said chain 0, the script always said
chain 2 — the peptide's own PHE3, an intra-peptide contact, not a groove contact).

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
| 7CIQ, hypothetical SEP6 on the fully unmodified backbone | **2.098 A** | 3 | 6 | chain-0 LYS69 NZ |
| 7CIR, hypothetical SEP6 on the P4-only backbone | **1.725 A** | 4 | 13 | chain-0 ILE65 CG2 |
| 7DYN, REAL SEP6, backbone as it actually deposited (moved) | **5.294 A** | 0 | 0 | chain-2 PRO382 CD (just a distant neighbor) |
| (for scale) 7CIR's real, unmodified Ser6 OG alone, no phosphate | 2.786 A | 0 | 1 | chain-2 PHE378 O |
| (for scale) 7CIQ's real, unmodified Ser6 OG alone, no phosphate | 3.530 A | 0 | 0 | chain-2 PHE378 CD2 (corrected; was mis-transcribed as chain-0 in the original write-up) |

The "closest clash" column names a real contact at the one oxygen rotamer this method
produces, but is **not** the identified mechanistic partner — see the rotamer-sweep
section below, which the audit added: across the full range of oxygen orientations the
tightest contact moves between several groove residues (ILE65, LYS69, TYR98) and the
peptide's own side chains, depending on angle. The "no room" conclusion is
rotamer-independent; the specific named atom is not.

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

## Rotamer sweep (added from the audit, independently re-verified)

The oxygen rotamer borrowed from P4 is one specific orientation; the audit asked whether
*some* rotation around the OG-P axis could relieve the clash instead of it being a fixed
artifact of that one borrowed rotamer. Swept all 360 degrees of rotation (`scripts/
analysis/rotamer_sweep_check.py`), re-run independently (not just trusting the audit's own
numbers) with a separate implementation:

- 7CIR: best achievable minimum distance over the full sweep = **2.340 A** (audit's own
  run: 2.272 A; same conclusion, small numerical difference from sweep step size).
- 7CIQ: best achievable minimum distance over the full sweep = **2.481 A** (audit: 2.439 A).

**No rotation clears the clash to a non-clashing distance** (>3.0 A) in either structure --
the best case anywhere in the sweep is still a real sub-2.5 A overlap. This is stronger
evidence than the original single-rotamer result: the "no room" finding survives
worst-case rotamer uncertainty, so it is not an artifact of which oxygen orientation got
borrowed from P4.

## Bottom line

**Direct, physical, atom-level answer**: P6 moves because its own phosphate group cannot
physically coexist with the groove floor at the backbone position the peptide uses when
P6 is unmodified, **regardless of how the phosphate's oxygens are rotated**. This is a
real steric incompatibility, not a subtle energetic preference or an artifact of one
rotamer choice -- the clash is large (1.7-2.5 A between heavy atoms that should be >3 A
apart, even at the best achievable orientation) and appears identically whether the rest
of the peptide is otherwise unmodified (7CIQ) or already carries the P4 phosphate (7CIR).
The peptide's only way to accommodate a P6 phosphate is to move P6 away from the groove
floor, which is exactly the 6.8 A shift already observed crystallographically.

**What this does NOT establish**: a specific named residue as "the" clash partner. ILE65
and LYS69 are real, confirmed groove-floor contacts at the one rotamer this method's
transplant produces, but the rotamer sweep shows the tightest contact shifts between
several groove residues (and sometimes the peptide's own side chains) depending on
oxygen orientation. Report the room problem, not a specific named culprit.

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
- Oxygen rotamer uncertainty is now directly tested (see sweep above), not just flagged --
  resolved in favor of the finding holding up.
- This explains the *driving force* (why P6 must move), not the exact magnitude or
  direction of its 6.8 A shift -- that's a separate question about where the backbone
  actually goes once freed from this constraint.
- `clash_report()` now filters by the `resolved` mask (an audit-found latent bug: an
  unresolved/placeholder-coordinate atom could otherwise sit undetected in the comparison
  set; harmless for 7CIR/7CIQ/7DYN here, since the one unresolved atom found was 47.6 A
  away, but worth having fixed before reuse on another family).
- 7CIQ's truth dump isn't in the same arm as 7CIR/7DYN's (`ARM_7CIQ` in the script);
  confirmed its coordinates are bit-identical across arms before relying on this, and the
  script now documents and automates the substitution instead of requiring a manual one.
