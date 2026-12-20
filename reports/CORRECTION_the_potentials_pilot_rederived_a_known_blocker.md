# CORRECTION: the potentials pilot re-derived a result the project already had

2026-12-19. Jobs 3696434 (cancelled), 3696605 (patch-state guard), 3696620/21/22/3696699
(crashed or cancelled). **No measurement was produced.**

## What I got wrong

I found `guidance_update: false` and `fk_steering: false` in all 40+ eval configs, treated it
as a discovery, and pre-registered a pilot around it
(`PREREG_steering_pilot_potentials_were_off.md`). **The project already knew.**
`RESULT_eval_cannot_steer.md` (2026-12-12, commit `74c8fa1`) records the same blocker, with
the same traceback, and specifies the fix. `RESULT_potentials_were_off.md` exists too.

I did not search `reports/` before pre-registering. That cost four GPU jobs and most of an
evening, and it put a stale claim — "nobody runs Boltz this way" framed as new — in front of
Saif as though it were a finding.

## What the crash actually is

```
diffusion.py:974  sample()        ->  potentials.py:41 compute_gradient
potentials.py:263 compute_args    ->  KeyError: 'symmetric_chain_index'
```

`SymmetricChainCOMPotential` is the only consumer of that key. It is produced by
`process_chain_feature_constraints`, called only when `compute_constraint_features=True`,
which is passed **only** from `data/module/inference.py:202`. The hydra training and
validation path never passes it. So the eval path cannot run the potentials, exactly as the
earlier report says.

## The one thing here that is new

`RESULT_eval_cannot_steer.md` lists under "Not claimed":

> One failed job; I did not try intermediate settings (e.g. `guidance_update` alone, which
> may not touch the symmetry potential).

**It does.** Job 3696620 ran `guidance_update: true` with `fk_steering: false` and crashed at
the same line, through the guidance path rather than the resampling path. That open question
is now closed: neither steering mechanism can run on this path, and the symmetry potential is
reached by both.

## New scoping, which changes what the fix would buy

The earlier report specifies the fix as "emit `symmetric_chain_index` from the training/eval
featurizer, computed by the same logic, not hardcoded". That is right and it is cheap --
`process_chain_feature_constraints` is a dozen lines over `structure.chains` and
`structure.connections`, both present on the training path.

But it would **not** give us "Boltz-1 as shipped". The other four constraint-based potentials
read `data.residue_constraints`, and `ResidueConstraints.load` is called **only** at
`inference.py:70`. On the training path it is `None`, so `process_residue_constraint_features`
takes its empty-tensor branch and `Potential.compute_gradient` returns zeros at
`index.shape[1] == 0`. So of the seven potentials:

| potential | on our eval path after the fix | why |
|---|---|---|
| SymmetricChainCOM | no-op | no symmetric chains in pMHC-I (MHC alpha + b2m + peptide) |
| **VDWOverlap** | **live** | needs only standard feats + `connected_chain_index` |
| **Connections** | **live** | needs `connected_atom_index`, computable from `structure.connections` |
| PoseBusters | no-op **after potfix2** | `rdkit_bounds_index` empty without `residue_constraints` |
| ChiralAtom | no-op **after potfix2** | `chiral_atom_index` empty |
| StereoBond | no-op **after potfix2** | `stereo_bond_index` empty |
| PlanarBond | no-op **after potfix2** | `planar_bond_index` empty |

**Correction, 2026-12-19, from job 3696853.** The four rows above originally read plain
"no-op", and that was wrong. With `compute_constraint_features` False the residue feature
dict is never built, so those keys are **absent, not empty**, and the potentials raise
`KeyError: 'rdkit_bounds_index'` rather than returning zeros. Emitting only the chain
constraints (patch state `potfix`) therefore just moved the crash from
`symmetric_chain_index` to the next missing key. State `potfix2` also calls
`process_residue_constraint_features`, whose else-branch emits all fourteen keys as empty
tensors when `data.residue_constraints is None`, which is what makes them genuine no-ops via
the `index.shape[1] == 0` guard. It reads nothing from disk. `potfix` was left intact rather
than overwritten, because job 3696852's exact-equivalence proof attests to that tree.

**Two of seven.** They happen to be the two that bear on our validity question -- steric
overlap and covalent connectivity, which is what the covalent gate measures -- so the
experiment is still worth doing. But it must be described as "VDW + Connections on", never as
"Boltz as shipped", and `PREREG_steering_pilot_potentials_were_off.md` is **withdrawn** on
that framing.

## Consequence for the repulsion pilot

`PREREG_afred_repulsion_pilot.md` makes the repulsion depend on `guidance_update`, which
cannot currently run. The AF3-ReD port is therefore **blocked behind the featurizer fix**,
not behind anything about the port itself. The port, its self-checks, the groove scope and
the declared patch state all stand; they have nowhere to run yet.

## The rule

**Search `reports/` for the question before pre-registering an experiment about it.** A
pre-registration is a claim that the question is open. Thirty reports exist; grepping them
costs seconds and would have redirected this evening to the featurizer fix, which is the
actual blocker and was specified a week ago.
