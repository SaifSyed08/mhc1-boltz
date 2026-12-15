# The conditioning pathway was never live — in training or in evaluation

Date: 2026-12-15. Records: 4nny/4nnx and 3fqt/3fqu, keyed noise, 50 samples,
one identical 4-record eval set (`_3fqB`) across all five arms.

## The observation that forced this

`both` = (conditioning ON, differential loss ON) and `diff` = (conditioning OFF,
differential loss ON) differ by exactly one thing: the phospho conditioning
pathway. On 4nny/4nnx they are indistinguishable:

| endpoint | both − diff | 95% CI | coupling |
|---|---|---|---|
| displacement \|dp\| | −0.0001 Å | [−0.0002, −0.0001] | — (SE 0.0000) |
| total error 2(m²+d²) | −0.0002 Å | [−0.0003, −0.0001] | 0.001 |

Two arms separated by a whole architectural pathway agree to the fourth decimal.
That is not a null result about conditioning; it is a null result about whether
conditioning was running. It was not — for two independent reasons, each
sufficient on its own.

## Fault 1: evaluation never attaches the conditioning module (silent)

`attach_phospho_conditioning` (`src/phospho_mask.py:166`) injects the mask with
**runtime forward hooks** on `input_embedder` and `rel_pos`. It is called from
exactly one place: `scripts/finetune_capacity.py:370`, the *training* script.

The eval path (`scripts/ls6_captest_eval.slurm`) never calls it — grep for
`attach_phospho|phospho_mask|import phospho` over the eval path returns nothing.
So eval loads the checkpoint into a stock `Boltz1`, which has no
`phospho_conditioning` submodule and no hooks. Lightning drops the weights and
says so, in one line buried in stderr:

```
Found keys that are not in the model state dict but in the checkpoint:
['phospho_conditioning.w_s.weight', 'phospho_conditioning.w_zi.weight', 'phospho_conditioning.w_zj.weight']
```

This appears in exactly the three conditioning arms' eval logs (sham 3680762,
sham_gm035 3680799, both 3680854) and in none of the six non-conditioning ones.
The discrimination is perfect, which is the proof: **every arm that trained a
conditioning pathway was evaluated with that pathway deleted.** Forward hooks
live on the module object, not in the state dict, so no checkpoint can carry
them. The failure is unconditional and silent — it is a warning, not an error,
and the job exits 0.

## Fault 2: the conditioning never left zero in training either

`conditioning_norms.py` on `runs/captest/both_4nny-4nnx_s20261214/final.ckpt`:

```
w_s   |W|=6.019e-03  ref(s_init.weight)=1.664e+02  ratio=3.617e-05
w_zi  |W|=2.331e-03  ref(rel_pos.linear_layer.weight)=1.190e+02  ratio=1.959e-05
w_zj  |W|=2.374e-03  ref(rel_pos.linear_layer.weight)=1.190e+02  ratio=1.995e-05
```

The pathway is initialised at zero and ended 3.6e-05 of the layer it feeds. The
mask flags ~10 of ~390 tokens, so at the base lr of 1e-5 over 200 steps it cannot
move. `finetune_capacity.py` now has a separate `cond_params` group and a
`--cond-lr` for exactly this, and prints a warning when `cond_lr == lr` — but
that code was written *in response to* job 3679328, which is the job that trained
`both`. Its log prints `[arm] attached PhosphoConditioning: 711 new parameters,
all zero` and no `[setup] optimiser:` line: it predates the param group.

So the base weights of `both` and `diff` evolved under effectively identical
gradients, which is why they agree to 1e-4 rather than merely being close.

## What this invalidates, and what survives

**Invalidated — uninformative about conditioning, not negative:**
- Every sampled comparison involving `mask`, `both` or `sham` as a *conditioning*
  arm. "mask ≈ ft" and "both ≈ diff" measure a deleted pathway.
- The sham-vs-`both` contrast as a test of conditioning specificity. Neither arm
  had live conditioning, so the contrast cannot speak to it. This is the contrast
  the audit asked for, and the answer is that it does not exist yet.

**Survives:**
- Everything comparing `zeroshot`, `ft` and `diff`. None of these has a
  conditioning pathway, none emitted the warning, and none is affected. The
  4nny/4nnx capacity result, the 3FQ transfer result and the total-error
  recomputation all stand as published.
- The sham arm as a control on the **differential target**, which is a loss term
  and is baked into the base weights that did load. Against `both` on 4nny/4nnx
  the differential target is still doing the work: displacement +0.8620 Å
  [+0.8398, +0.8822], 0/50 samples better; total +0.6507 [+0.6076, +0.6925]. A
  permuted target wrecks the model whether or not conditioning is live.

**The honest summary of the conditioning hypothesis: untested.** Not refuted. Two
compounding faults meant no experiment in this project has ever evaluated a live
conditioning pathway, so there is no evidence either way.

## Why it went unnoticed for so long

The two faults mask each other. Fault 2 makes the trained conditioning weights
negligible, so even a correct evaluation would have shown `both ≈ diff` — and
fault 1 guarantees it. Each fault independently predicts the observed null, so
the null looked like a replicated finding instead of a broken instrument. The
`both ≈ diff` agreement to 1e-4 is what separates them: a *small* live pathway
would give a small difference, not none.

## Fix, in order

1. **Attach at eval.** The eval path must call `attach_phospho_conditioning` with
   the same `mask_fn` as the arm trained with, *before* the checkpoint loads, and
   then assert the load reported zero unexpected and zero missing keys. A silent
   key-drop must become a hard failure — see the standing rule below.
2. **Re-train the conditioning arms with `--cond-lr`** large enough to leave
   zero, with the activation probe (`probe_activation`) reported at step 0 and at
   the end, so "it trained" is measured, not assumed.
3. **Only then** is sham-vs-`both` a conditioning control.

## Standing rule this generalises to

*A checkpoint that loads with dropped or missing keys has not loaded.* Any
pathway attached at runtime — forward hooks, monkey-patched submodules, anything
not in the module tree at construction — must be reattached by every consumer of
the checkpoint, and every load must assert an exact key-set match. `strict=False`
on a state-dict load converts an architectural mismatch into a silent null
result, and a null result is the one outcome that looks like an answer.
