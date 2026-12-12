# The P4 phosphate error is one interaction: the model will not approach Glu63

2026-12-11. **No new inference** for the core result -- scored on the 20
`prune` structures already on disk, against the 7DYN crystal, superposed on the
MHC Ca 1-180 groove frame (`scripts/pose_rmsd.py`).

## The two phosphates in 7DYN are different problems

| | crystal burial | crystal B/meanB | polar MHC atoms within 4.5 A | prediction error spread (20 samples) |
|---|---:|---:|---|---|
| **P4** | 0.528 | **1.30** (well determined) | **Arg62 2.70 A**, Glu63 4.47, Glu163 4.49 | **2.20 - 2.91 A** |
| P6 | 0.043 | 1.85 scored / 2.71 all-atom | **none** -- unanchored | 0.28 - 4.64 A |

This split governs everything else:

- **P6 is a sampling problem.** Error ranges over 4.4 A, and one sample in 20
  puts the phosphorus **0.28 A** from the crystal with peptide Ca RMSD **0.532 A**
  -- inside the project's 0.66 A target. **The correct pose is generated.**
  `RESULT_bestofn.md` concluded it was absent from the distribution; that was the
  unpatched arm. But P6 is also unanchored and its crystal position is flagged
  by our own tooling as "not a position" (B/meanB 2.71), so a sub-Angstrom hit
  there is partly luck against a fuzzy target. **P6 is the soft target.**
- **P4 is not a sampling problem.** Error spans 2.20-2.91 A -- a 0.71 A spread
  around a 2.5 A floor. No amount of best-of-N closes a systematic 2.2 A offset
  with that little variance. **P4 is the real target, and it needs conditioning
  or a model change, not more samples.**

## The defect, localised to one contact

Distances from the P4 phosphate oxygens, `prune`, 20 samples:

| partner | crystal | predicted | error |
|---|---:|---:|---:|
| **Arg62** (NE/NH1/NH2) | 2.70 A | 3.09 +- 0.41 | **+0.39** |
| **Glu63** (OE1/OE2) | 4.47 A | **8.17 +- 0.35** | **+3.70** |

**The model forms the Arg62 salt bridge in 20/20 predictions and gets it nearly
right. It then swings the phosphate to the far side, away from Glu63, in
20/20 -- and 0/20 samples come closer to Glu63 than the crystal does.** The sd
of 0.35 A makes this deterministic, not stochastic. Glu63 is missed at a 4.5 A
cutoff in **20/20**; Glu163 in only 2/20.

That single rotation about the Arg62 anchor accounts for essentially the whole
2.5 A P4 position error. The crystal tolerates a phosphate 4.47 A from a
glutamate carboxylate -- an anion-anion contact at close range, presumably
because Arg62 bridges both and the groove constrains the alternative. **The model
refuses that arrangement.**

## Mechanism: NOT established. Charge and length are confounded.

The obvious reading is electrostatic repulsion, and across the P4 arms the
gradient is clean:

| P4 | formal charge | distance to Glu63 | side-chain reach |
|---|---|---:|---|
| ALA | 0 | 6.67 +- 0.05 | shortest (CB) |
| SER | 0 | 7.08 +- 0.17 | OG |
| ASP | -1 | 7.45 +- 0.24 | OD |
| GLU | -1 | 7.87 +- 0.85 | OE |
| SEP | -2 | 8.17 +- 0.35 | longest |
| *crystal SEP* | *-2* | ***4.47*** | |

**This is not evidence of electrostatics.** Charge and side-chain reach increase
in the *same order* across that set, and if every side chain points away from
Glu63 then a longer one measures further by geometry alone. The two explanations
are perfectly collinear here and cannot be separated.

**The decisive test is running** (job 3671166): **ASN vs ASP** and **GLN vs GLU**
at position 4 -- isosteric pairs, same heavy-atom count and reach, formal charge
0 instead of -1. If charge drives it, ASN sits closer to Glu63 than ASP and GLN
closer than GLU. If ASN ~= ASP and GLN ~= GLU, the whole gradient is length and
the electrostatic reading is dead.

Note independently of charge: **even neutral ALA is predicted 6.67 A from Glu63,
2.2 A further than the crystal's charged phosphate.** So at most ~1.5 A of the
3.70 A is attributable to charge even if the electrostatic reading survives; the
remaining ~2.2 A is a charge-independent baseline displacement.

## Best-of-N cannot be rescued by confidence

Across the 20 `prune` samples, P6 phosphorus error ranges 0.28-4.64 A while
`complex_plddt` ranges **0.959-0.966** -- the entire accuracy spread sits inside
0.007 of confidence. Spearman(confidence, P6 error) = **-0.32** for pLDDT and the
ranking score, -0.26 iptm, -0.24 ptm; **n=20, p ~ 0.17, not significant**. Signed
correctly, far too weak to use.

In practice: **best-of-20 by confidence selects P6 = 1.66 A. The true best is
0.28 A.** Any best-of-N story needs a different ranker.

A physics-based ranker was tried and **failed for a good reason**: the crystal's
P6 phosphate has **zero** cationic contacts within 4 A (nearest 7.11 A), so there
is no salt bridge at P6 to score. I had imported "Arg62 anchors the phosphate"
from the EPR/Patskovsky context and applied it to the wrong position in a
different structure. At **P4** the Arg62 anchor is real -- but the model already
forms it in 20/20, so it cannot discriminate there either.

## Arm ranking for placement, which inverts our own patch

| arm | P4 P-dist | P6 P-dist |
|---|---:|---:|
| `prune` (atom set only; upstream's current behaviour) | **2.56** | **2.00** |
| `off` (our pinned v1.0.0) | 3.05 | 3.24 |
| `treatment` (parent typing, our patch) | 5.22 | 7.03 |
| `sham` (wrong parent) | 6.36 | 10.72 |

**`prune` is the best configuration for the pose.** Parent typing *hurts*
placement badly while fixing bond geometry (22/60 -> 1/60 broken C-N); see the
superseded banner on `RESULT_typing_position.md`.

## What to do next, in order

1. Resolve charge-vs-length (3671166, running).
2. Restrain the phosphate toward Glu63 and see whether the rest of the pose
   follows or the model fights it. This is now a **single-distance** target with
   a crystal value, not the six-window guess of the voided restraint run -- and
   it must use `protenix_base_constraint_v0.5.0`, since the default checkpoint's
   contact embedder returns `None`.
3. Try Boltz-1's own steering potentials (`fk_steering`, `guidance_update`),
   which are `false` in every config we have ever run.
4. 200-sample `prune` (3671167) to measure how often P6 lands under 1 A.

## Not claimed

- One record (7DYN), one checkpoint, one sequence, n=20 for the core numbers.
- Burial and distance disagree here, and **distance is the one that matters**;
  nothing in this file should be read against the burial reports.
- Not independently audited.
