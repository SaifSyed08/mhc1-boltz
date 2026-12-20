# The one live potential has no repulsive branch, and every real violation is on the other side

2026-12-19. **EXPLORATORY** — one seed block, n = 50, single family. Jobs 3696891
(potentials on) against the stored 3684xxx block (potentials off), same seed 20261216, same
checkpoint, same records, scored with `scripts/analysis/basin_at_n200.py` — the script that
produced the baseline, so this is a difference and not a redefinition.

## The matched comparison: nothing moves

| metric | potentials **off** | potentials **on** |
|---|---:|---:|
| 7CIR chemically intact (B0) | 14/50 | 13/50 |
| 7DYN chemically intact | 1/50 | 1/50 |
| B1 assignment | 6/50 = 0.120 | 6/50 = 0.120 |
| B2 accuracy ≤ 1.10 Å | 0/50 | 0/50 |
| B3 strict | 0/50 | 0/50 |
| mean A→A | 2.322 Å | 2.321 Å |
| mean A→B | 1.621 Å | 1.614 Å |
| mean B→B | 0.957 Å | 0.957 Å |
| 7DYN positive control | 32/50 = 0.640 | 32/50 = 0.640 |

Differences at the **0.001 Å** level on all three endpoints at once. This corroborates, on the
hydra path and at a matched seed, the indirect hint recorded in `RESULT_eval_cannot_steer.md`
("on `boltz predict`, enabling potentials barely moved pose quality on 7DYN").

## Why: the potential and the defect are on opposite sides of the bound

`ConnectionsPotential` is a `FlatBottomPotential` whose `compute_args` sets
**`lower_bounds = None`** (`potentials.py:209`), which `FlatBottomPotential` expands to
`-inf`. Its `neg_overflow_mask` can therefore never be true: it penalises a restrained
distance only when it **exceeds** the 2.0 Å buffer. It pulls together; it never pushes apart.

Measured distances at the restrained bonds, 50 samples, potentials off
(`scripts/analysis/restrained_bond_lengths.py`). The covalent gate accepts C(i)–N(i+1) in
1.20–1.45 Å:

```
7cir  bond 0  crystal 1.330  pred mean 1.374  min 1.140  max 1.632
              < 1.20 A (gate fails, potential CANNOT act)   3/50
              > 1.45 A (gate fails)                        13/50
              > 2.00 A (potential DOES act)                  0/50
7cir  bond 1  crystal 1.326  pred mean 1.228  min 0.788  max 1.563
              < 1.20 A                                     19/50
              > 1.45 A                                      3/50
              > 2.00 A                                       0/50
7dyn  bond 1  crystal 1.327  pred mean 1.120  min 0.819  max 1.506
              < 1.20 A                                     35/50
              > 2.00 A                                       0/50
```

**Zero of 50, on every one of the six restrained bonds in both records, ever exceeds the
buffer.** The largest distance seen anywhere is 1.696 Å. Meanwhile the dominant violation is
compression — down to **0.788 Å**, against a 1.33 Å crystal bond — which is exactly the
0.972 Å failure this project documented in `check_chem_validity.py`'s own header.

So the diagnostic's step-0 reading of `‖grad‖ = 1.414, nnz = 6` is real but misleading about
utility: at step 0 the structure is near-pure noise and every distance is enormous, so the
potential fires and helps assemble the chain — something the denoiser does unaided. By the
time geometry is near-final it is identically zero. **It does work only where no work is
needed, and it is the wrong shape for the defect even in principle.**

This is the deepest reading of the gating question. The connection fields were inverted, so
the restraints pointed at the wrong atoms; corrected, they point at exactly the right bonds;
and the potential attached to them still cannot repair the violation those bonds actually
exhibit.

## What would work, and where it already lives

`PoseBustersPotential` takes **both** bounds — `lower_bounds = feats['rdkit_lower_bounds']`
and `upper_bounds = feats['rdkit_upper_bounds']` (`potentials.py:188-190`) — so it is the one
potential that can penalise a compressed bond. It is also one of the four that are no-ops on
the hydra path for want of `data.residue_constraints`, which only
`ResidueConstraints.load` at `inference.py:70` ever populates.

**The capability we need is the one the hydra path structurally lacks**, and it works on the
native path today with no code change
(`boltz predict --sampler_preset hydra --checkpoint <ours>`, all five sampler parameters
matched). That is now the motivated experiment, not a four-block repeat of this null.

## Not claimed

- One seed block, n = 50, one family (RRFSRSPIRR). The null is reported as exploratory.
- Not "potentials do not help Boltz". Two of seven were live; the measurement says nothing
  about the other five, and the one that addresses our defect was not among them.
- No claim that PoseBusters *will* fix the compressed bonds — only that it is the only live
  candidate with a lower bound, which is a necessary condition, not a sufficient one.
