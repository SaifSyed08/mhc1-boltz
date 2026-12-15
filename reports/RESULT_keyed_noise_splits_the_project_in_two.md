# Every baseline uses keyed noise; no capacity-test arm does
Found while chasing a 91% disagreement between two runs of the SAME pretrained weights on
7s7e/7s7f (displacement error 0.298 against 0.569).

## The mechanism, established step by step
1. The two eval configs differ on **one line**: the split file. Sampler settings, MSA depth and
   cropping are identical.
2. The checkpoints are the **same model**: `ckpt_diff.py` on a compute node reports
   `diffusion_process_args` identical key for key, and **0 of 3709 shared tensors differ,
   max|diff| = 0.000e+00**. The only difference is 2902 `confidence_module.*` keys absent from
   the re-saved copy, and confidence prediction is off in both.
3. `bp_r0`'s unmodified-state dumps are **hardlinks** (same inode 144140200036037738, same md5)
   shared with `bp_r2` and `ctamp_w0`. That is deliberate and explicit in the scripts:
   `ln -sfn .../typing_off/structures/$r` -- the A records are sampled ONCE in `typing_off` and
   reused by every guidance arm, because guidance modifies only the phosphorylated member.
4. `typing_off` was produced from the plain pretrained checkpoint -- **with keyed noise**.
5. **`BOLTZ_KEYED_NOISE` is set by 16 scripts**, including `ls6_typing.slurm`,
   `ls6_bondproj_pilot.slurm`, `ls6_contrast_amp.slurm` and `ls6_seed_sweep.slurm`. **Neither
   `ls6_captest_eval.slurm` nor `ls6_eval_val99.slurm` sets it.**

## The signature matches exactly
Keyed noise gives the two states a correlated noise stream, so it cancels in their DIFFERENCE.
The effect is therefore largest where the true displacement is smallest:

| pair | true \|disp\| | keyed (bp_r0) | unkeyed (capeval) | disagreement |
|---|---|---|---|---|
| 7s7e/7s7f | 0.143 | 0.298 | 0.569 | **91%** |
| 7s8f/7s8a | 0.290 | 0.448 | 0.593 | 32% |
| 4nny/4nnx | 1.698 | 0.993 | 1.019 | 2.6% |

And in the decomposition the effect sits precisely where predicted -- on the differential
component, not the shared one:

| pair | arm | shared m | **diff d** |
|---|---|---|---|
| 7s7e/7s7f | bp_r0 (keyed) | 0.508 | **0.129** |
| 7s7e/7s7f | capeval_zeroshot (unkeyed) | 0.438 | **0.260** |

**Keyed noise halves d and leaves m almost unchanged.** That is the definition of what it was
built to do, and it is not a defect -- it is a variance-reduction device working as designed.

## What this invalidates, and what it does not
**STILL VALID -- every within-run comparison.**
* The capacity test: `zeroshot`, `ft`, `diff`, `sham` were all sampled WITHOUT keyed noise,
  through one pipeline. `ft` beating `diff` stands. So does the generalisation result, which is
  `ft` against `zeroshot` on identical records in one config.
* The guidance track: all those arms were sampled WITH keyed noise, consistently.
* Zero-motion baselines (1.698, 1.843, 2.314 ...) are properties of the CRYSTALS, not of any
  run, so "beats zero-motion" is comparable everywhere.

**NO LONGER VALID -- any number from one side quoted against the other.**
* The capacity bar. `BASELINE_4nn_capacity_bar.md` set the bar at 0.944-1.015 A from keyed
  baseline arms, and the capacity arms were then judged against it unkeyed. Those are different
  measurements of different quantities.
* `zeroshot 1.019` against `bp_r0 0.993` -- I reported these as agreeing. On this pair they do,
  because 4nny/4nnx has a large true displacement; the agreement is a coincidence of that pair.

**OVERSTATED -- the shared-error dominance.**
`RESULT_shared_error_dominates_every_family.md` is computed on keyed arms, which suppress d and
leave m alone. The ratio is therefore inflated in favour of the shared term. On 7s7e/7s7f the
honest unkeyed ratio is m/d = 0.438/0.260 = **1.7x**, not 0.508/0.129 = 3.9x. **The conclusion
survives in direction -- shared still exceeds differential -- but every ratio in that table
should be read as an upper bound until recomputed unkeyed.**

## The rule this breaks
"Publish only what one computation produced." Two sampling regimes have been in use all along,
each self-consistent, and nothing in an arm's name or in a report said which one it came from.
The guidance arms and the fine-tuning arms were never comparable, and five hours of this session
compared them without noticing. The check that caught it was a 91% disagreement between two
measurements that should have been identical -- which is exactly the kind of disagreement that
gets rationalised as seed noise when the numbers are closer together.
