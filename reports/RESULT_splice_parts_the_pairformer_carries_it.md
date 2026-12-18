# RESULT: the pairformer is both sufficient and necessary for fine-tuning's recall gain — and three parts that moved more are neither

Date: 2026-12-18. Author: saifsyed08.
Jobs 3691075 (`only_`) and 3691076 (`without_`), arms built by
`scripts/splice_trunk_parts.py` (job 3683548), keyed noise, 50 samples/record,
pair 4nny/4nnx. Both jobs report `rc=1`; **the work succeeded** — the non-zero
exit is the same cosmetic arm-name mismatch in the chemistry reporter seen on
3684866-69 and 3691074 (`!! chemistry check produced no row for
splice_without_pairformer`), and every arm wrote its table.

This is a **weight** splice between two checkpoints (pretrained `base`, fine-tuned
`donor`), not a representation splice between two inputs. Diffusion is taken from
`base` in every arm.

## The double dissociation

Metric: RMSE of the predicted peptide displacement against the true displacement,
Å. Predicting **no motion** scores 1.698 (= |dp|, the true 4nny→4nnx separation).
Matched anchors from earlier runs: fully fine-tuned 0.481, the `FP` arm
(whole donor trunk + base diffusion, which is this experiment with "part" = the
entire trunk) 0.497, pretrained ≈ 0.97, sham control 1.340.

| part | ΔL2 under FT | `only_` (sufficient?) | gain recovered | `without_` (necessary?) | gain retained |
|---|---|---|---|---|---|
| embed | 7.324e-04 | 0.973 | −0.6% | 0.499 | 99.6% |
| msa | 9.634e-04 | 0.968 | 0.4% | 0.502 | 99.0% |
| **pairformer** | 1.636e-03 | **0.504** | **98.5%** | **0.965** | **1.1%** |
| recycle | **1.843e-03** | 0.973 | −0.6% | 0.497 | 100.0% |

(Fractions against the 0.97 → 0.497 span. `heads` is inert, 0/2 tensors differ,
and was excluded as uninformative by design.)

**Transplanting only the fine-tuned pairformer into the pretrained model recovers
essentially the whole gain. Removing only the pairformer from the fine-tuned model
abolishes it entirely.** The other three parts are individually neither sufficient
nor necessary. This also explains the parent script's sub-additivity puzzle
(FP + PF = −0.8728 against FF's −0.7663): the parts do not add because one part
carries it.

## The nulls are not the trivial kind

The script's own docstring warns that a null from a part that barely moved is
trivial — the trap the conditioning arms fell into, where a pathway was reported
as tested while its weights had never left zero. **That warning does not apply
here.** Every one of the four parts moved, and **`recycle` moved the most of
all** (1.843e-03, above pairformer's 1.636e-03) while recovering −0.6% and
retaining 100%. Movement under fine-tuning and causal responsibility are
dissociated across these parts.

## Independent corroboration from the chemistry

The covalent check was not part of the hypothesis and agrees with it. The three
non-carrying `only_` arms produce near-identical structures — worst violations
match to the third decimal across embed/msa/recycle (4nny#3 C6-N7
1.475/1.479/1.475; #5 1.497/1.498/1.498; #8 C1-N2 1.451/1.451/1.451) and all
three sit at 50-51/100 intact. **`only_pairformer` differs** — 60/100 intact, a
different worst case (4nny#2 C8-N9 1.200). So those transplants are near no-ops
on the output, and the pairformer transplant actually changes the prediction.

## What this does not establish

- **AMENDED 2026-12-18 — the narrowing is far weaker than the tensor count implied,
  and one of my inferences above is weakened by it.** Measured in **parameters**, not
  tensors:

  | part | tensors | % tensors | parameters | % params |
  |---|---|---|---|---|
  | diffusion | 838 | 22.6% | 294,345,246 | **65.9%** |
  | pairformer | 2544 | 68.6% | 147,400,704 | 33.0% |
  | msa | 226 | 6.1% | 3,211,904 | 0.7% |
  | embed | 93 | 2.5% | 1,399,408 | 0.3% |
  | recycle | 6 | 0.2% | **164,864** | 0.04% |
  | heads | 2 | 0.1% | 8,256 | 0.002% |

  Diffusion is held fixed in every arm, so the experiment only varied the trunk
  (152,176,880 params). **The pairformer is 96.9% of trunk parameters.** Localising
  the gain to it therefore excludes only **3.1%** of what varied — in parameter terms
  this is close to vacuous as a narrowing, where "2544 of 2869 tensors" (88.7%) made
  it sound like a real one. The *dissociation* stands; the *localisation* adds little
  to the parent trunk result.
- **AMENDED — "recycle moved most yet did nothing" is weaker than I stated.** That is
  true of *relative* L2 (1.843e-03 vs the pairformer's 1.636e-03) but recycle holds
  164,864 parameters against the pairformer's 147,400,704. Since relative L2 is
  ‖Δ‖/‖W‖, the pairformer's **absolute** parameter movement is much larger.
  **MEASURED 2026-12-18 (job 3692459), replacing that inference:**

  | part | params | ‖ΔW‖ | ‖W‖ | relative | RMS change / param |
  |---|---:|---:|---:|---:|---:|
  | pairformer | 147,400,704 | **5.8430** | 3571.71 | 1.636e-03 | 4.813e-04 |
  | diffusion | 294,345,246 | 2.7572 | 2308.55 | 1.194e-03 | 1.607e-04 |
  | msa | 3,211,904 | 0.7168 | 744.07 | 9.634e-04 | 4.000e-04 |
  | embed | 1,399,408 | 0.2489 | 339.86 | 7.324e-04 | 2.104e-04 |
  | recycle | 164,864 | **0.2472** | 134.14 | 1.843e-03 | **6.087e-04** |
  | TRUNK | 152,176,880 | 5.8972 | 3666.64 | 1.608e-03 | 4.780e-04 |

  The measured ratio is **23.6×**, not the ~30× I inferred from √params — the
  inference was the right order and the wrong number, which is why it should not have
  been reported as one. **The pairformer is 99.1% of the trunk's ‖ΔW‖**, even more
  concentrated than its 96.9% parameter share, so localising within the trunk captures
  essentially the entire update and narrows almost nothing.

  On the mass-independent measure, **recycle's RMS change per parameter (6.087e-04) is
  the largest of any part, 1.26× the pairformer's** — but it holds 894× fewer
  parameters, so its total contribution is 4% of the pairformer's. "Recycle moved most
  and did nothing" is therefore true per-parameter and false in total. So movement and responsibility are dissociated on the
  relative measure only; on an absolute measure the pairformer did move most, and the
  nulls from embed/msa/recycle are partly explained by how little mass they hold. The
  claim that these nulls are not the trivial-inertness kind still holds — every part
  moved — but they are not the strong counterexample to "movement predicts
  responsibility" that I presented.
- **One pair, and it is the trained pair.** Only 4nny/4nnx was scored. This says
  where the gain on the pair the model was fine-tuned on lives. It says nothing
  about the transfer damage on the unseen pair (3fqt/3fqu), which is the question
  the parent splice raised (124% of the damage attributed to the trunk) and which
  these two jobs do not address.
- **No within-part resolution.** "The pairformer" is 2544 tensors across many
  blocks; this does not say which.
- **The structures are half-broken.** 50-61/100 pass the covalent gate. Every RMSE
  above is computed over samples of which roughly half have backbone violations,
  the same caveat that applies to the rest of this programme.
- **All ΔL2 are ~1e-3.** Fine-tuning moved every part very little in relative
  terms; this is a sensitivity result about a small perturbation.
