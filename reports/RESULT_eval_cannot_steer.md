# The eval path *cannot* run with steering on — and the blocker is a no-op

2026-12-12. Job 3672193 (**FAILED**, 4m21s), paired against 3672192 (completed).

## What happened

To test whether our val99 numbers are comparable to a default Boltz-1 user's,
I ran the same checkpoint twice: steering off (the config default) and steering
on, via `EVAL_EXTRA="model.steering_args.fk_steering=true
model.steering_args.guidance_update=true"`.

**The steering-on arm crashed on all three ranks**, and not for memory — which
is what the config comment predicts and what I expected:

```
model.py:340            structure_module.sample(...)
diffusion.py:622        component_energy = potential.compute(...)
potentials.py:263       pair_index = feats['symmetric_chain_index'][0]
KeyError: 'symmetric_chain_index'
```

So **the hydra train/eval path cannot run with the steering potentials at all.**
`boltz predict` can — the chem-intervention arms ran fine with them enabled
(`RESULT_potentials_were_off.md`) — because the two paths use different
featurizers, and only the predict one emits that key (`featurizer.py:1123`).

**This strengthens, and partly corrects, the earlier finding.** Our val99
numbers were not merely *measured* with steering off; on this code path they
**could not have been measured any other way**. The config comment frames it as
a deliberate methodological choice, which is true as far as it goes, but it is
also a hard requirement of the path. Anyone repeating this will hit the same wall.

## The blocker is a potential that would do nothing

`potentials.py:252` — `SymmetricChainCOMPotential`, first in `get_potentials()`
— is the **only** consumer of `symmetric_chain_index`. The other six
(`VDWOverlap`, `Connections`, `PoseBusters`, `ChiralAtom`, `StereoBond`,
`PlanarBond`) do not touch it.

And `featurizer.py:1116-1119` shows the key is `torch.empty((2, 0))` whenever a
complex has **no** symmetric chains. A pMHC-I complex is MHC α + β2m + peptide,
three distinct sequences — **no symmetric chains, so that potential is a no-op
on every record in our set.**

**The crash is a missing dictionary key for a term that would compute nothing.**

## What this costs, and the fix it specifies

It costs the measurement. "What does Boltz-1 with upstream defaults score on our
split?" is **unanswered**, and therefore so is "is our 0.744 Å comparable to
MHC-Fine's 0.66 Å?" The honest answer to that question today is: *we have not
measured it, and the code path prevents us from doing so without a change.*

The change is small and specified:

- **Emit `symmetric_chain_index` from the training/eval featurizer**, computed by
  the same logic as `featurizer.py:1109-1119` — **not** hardcoded to an empty
  tensor. Hardcoding would be correct for pMHC-I and silently wrong for any
  record that does have symmetric chains, and val99 has 99 records I have not
  individually checked.
- Alternatively, drop `SymmetricChainCOMPotential` from `get_potentials()` for
  the eval path only. Equivalent here, uglier, and it diverges from upstream in
  a way the first option does not.

**Deliberately not done before the 15th.** It modifies vendored upstream code,
and any number produced from a patched featurizer would itself need validation
that the patch changed nothing else — which is a second experiment, not a free
one. Three days out, documenting the blocker precisely is worth more than a
rushed number.

## What we can say instead

- The **relative** val99 comparisons are unaffected: fine-tune vs pretrained runs
  through the same path with the flag held constant, so it cancels. The
  **−0.248 Å** matched-depth result is untouched.
- An indirect hint, not a result: on `boltz predict`, enabling potentials barely
  moved pose quality on 7DYN (`prune` pepCα 0.609 with them on against a 0.623
  median at n=200 with them off). That suggests the steering effect on this
  system is small — but it is a different code path, a different metric and n=10
  against n=200.

## Not claimed

- One failed job; I did not try intermediate settings (e.g. `guidance_update`
  alone, which may not touch the symmetry potential).
- I have not verified that every val99 record lacks symmetric chains — that is
  precisely why the fix must compute the key rather than stub it.
- No claim that steering would or would not change our numbers. That is the
  measurement this blocks.
