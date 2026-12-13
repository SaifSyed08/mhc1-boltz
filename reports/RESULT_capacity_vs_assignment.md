# Capacity or assignment? Both — on different parts of the same molecule.

Saif's framing: *"Boltz has sufficient generative capacity but insufficient
ability to assign the correct conformation to the correct chemical state."*
Measured against the 20 free samples already on disk (2 seeds, zero GPU),
`score_restraint_v2` scoring, groove-180 frame.

## The backbone: the framing is exactly right

| quantity | best | median | worst | oracle best-of-20 gain |
|---|---:|---:|---:|---:|
| peptide Cα RMSD | **0.385** | 0.612 | 2.092 | **−37%** |
| P6 Cα error | **0.333** | 0.682 | **4.738** | — |
| P7 Cα error | **0.439** | 0.894 | 4.189 | — |
| max(P6, P7) Cα | **0.470** | 0.926 | — | **−49%** |

- **65% of samples already meet the 0.66 Å bar.** 13 of 20.
- The bad-mode rate is **45%** (P6 or P7 Cα error > 1.0 Å).
- P6 Cα spans **0.333 to 4.738 Å — a 14× spread within one unchanged input.**
- **A perfect selector would cut the P6/P7 error in half (−49%).**

The good conformation is in the distribution, roughly every other sample, and
nothing in the pipeline picks it. **Confidence cannot do it** — a previously
measured rank-1 pose was 1.96 Å wrong while scoring 49 kcal "better". That is an
assignment failure, exactly as stated.

*One honest deflation: the 0.66 Å bar sits inside crystal-to-crystal
reproducibility (same-state pairs 0.287–0.870 Å), so "65% meet the bar" partly
reflects a loose bar. The 14× P6 spread and the −49% oracle gain do not depend
on the bar at all.*

## The phosphate: the framing fails, and not marginally

| quantity | best | median | worst | oracle gain |
|---|---:|---:|---:|---:|
| phosphorus position error | **2.323** | 2.838 | 3.488 | **−18%** |

- **0 of 20 samples are under 2.0 Å. Not one. Not under 3.0 Å either, for 12 of
  them.**
- The whole distribution lies between 2.32 and 3.49 Å, so **there is nothing to
  select.** A perfect oracle buys 18%, and its "best" answer is still 2.3 Å wrong.

This cannot be an assignment failure, because **no correct conformation is ever
generated.** And it is not a reachability failure either: the same backbone
admits the right placement at **0.289 Å** (`RESULT_the_error_is_one_rotamer.md`).
The model *can* make it and never does.

## One cause, two symptoms

Both follow from the verified fact that **the chemical state is not represented**
— a phosphoserine's residue type is `UNK`, in v1.0.0 and in the current 2.2.0
release (`RESULT_there_is_no_phospho_token.md`). With the state absent, the
conditional distribution collapses toward the unconditional one. What happens
next depends on whether the correct feature exists in that unconditional
distribution:

| | exists unconditionally? | consequence |
|---|---|---|
| **peptide backbone** | **yes** — ordinary peptides bulge every which way, so good P6/P7 geometries are sampled anyway | mass is in the right place ~55% of the time; the state cannot be used to **select** it → **ASSIGNMENT FAILURE** |
| **phosphate position** | **no** — an unmodified peptide has no phosphate, so there is no unconditional mode to fall back on | no mass anywhere near the answer → **GENERATIVE FAILURE** |

So the sharpened version of the thesis:

> **Boltz has sufficient generative capacity for the parts of the structure that
> exist independently of the modification, and cannot assign them to the state.
> For the parts that exist only because of the modification, it has no capacity
> at all. Both because the state is not in its vocabulary.**

## What each half implies, and they differ

- **The assignment half is attackable now, without retraining.** A better
  selector is worth up to −49% on P6/P7, and best-of-N and reranking become
  first-class interventions rather than afterthoughts. The open question is
  whether *any* computable score identifies the good mode; confidence does not.
- **The generative half is not.** No amount of sampling, reranking or restraint
  reaches a mode with no mass. That half needs the state in the input — which is
  what `patches/parent_typing.py` tests parameter-free (jobs 3674387/3674388),
  and what a trained per-modification token would fix properly.

## Limits
- n=20, two seeds, one deposit (7DYN), one restraint-free condition.
- "Oracle" means best-of-20 by **true** error, so it is an upper bound on any
  selector, not an achievable method.
- The 1.0 Å bad-mode threshold is a choice; the 14× P6 spread is not.
- Phosphorus error is one atom. The `0.289 Å reachable` figure comes from a
  torsion scan on a fixed backbone, a different construction from these samples.
