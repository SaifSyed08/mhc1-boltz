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

**Keyed noise halves d and leaves m almost unchanged.**

## WHICH SIDE IS CORRECT -- I had this backwards
I first wrote this up as keyed noise "suppressing" the differential, implying the unkeyed
numbers were the honest ones. **That is wrong, and `RESULT_keyed_noise_instrument.md` (2026-12-13)
already established why.** Phosphorylation adds four atoms (`P`, `O1P`, `O2P`, `O3P`), and
upstream draws noise as `torch.randn(shape)` -- by POSITION in a stream. Insert four atoms and
every atom after them receives different noise, so an identically seeded unkeyed pair never had
matched noise at all. The measured same-recipe run-to-run median is **0.171 A**, which that
report calls "the same order as the effects being chased".

So the correct reading is the reverse of what I wrote:
* **keyed d = the differential with the noise field held fixed.** Its null is zero by
  construction. `d_pred[k] = peptide(B,k) - peptide(A,k)` is the effect of adding the phosphate,
  not a difference of two independent draws.
* **unkeyed d = that differential PLUS a full re-draw of the noise field.** On 7s7e/7s7f the
  excess is 0.260 - 0.129 = **0.131 A**, which matches the 0.171 A run-to-run figure in
  magnitude.

The instrument is not a variance-reduction convenience. It carries seven tested properties
(determinism, order invariance, count invariance, exact normality with KS 0.0040 against a
0.0073 critical value, collision freedom, hetero-chain invariance, disjoint key spaces) and six
mutants that the suite is required to catch. It also found that 7rzd/7rzj shared only 0.729 of
atom keys because deposits interleave different numbers of discarded water and ion chains -- so
7ciq/7dyn coupling perfectly was luck, not method.

**Therefore the keyed arms are the correct measurements and the UNKEYED capacity-test arms are
the contaminated ones.** Every unkeyed differential number in this session -- `ft` 0.491,
`diff` 0.504, the per-state and per-residue decompositions -- carries noise-redraw contamination
of order 0.13-0.17 A. Comparisons BETWEEN unkeyed arms remain valid because the contamination is
common to them; their absolute differential values overstate the error.

## THE SHARPEST FORM OF IT: the capacity test TRAINED keyed and EVALUATED unkeyed
`src/paired_training.py` installs a patched `AtomDiffusion.forward` whose noise comes from
`Coupling.noise_for(keys, ...)` -- keyed on atom identity, "identical wherever a key repeats" --
and `finetune_capacity.py` wraps every training step in `PT.coupled(AtomDiffusion, coup, tag,
keys_fn_for(...))`. So **the differential loss was supervised on matched noise**: what it
penalised really was the phosphate's effect, with the noise field held fixed.

The evaluation of those same checkpoints then ran through `ls6_captest_eval.slurm`, which did
not set `BOLTZ_KEYED_NOISE` at all.

**Trained on the correct instrument, measured with the contaminated one.** The differential the
model was taught to fix is the keyed one; the differential it was then scored on is that plus a
noise re-draw of order 0.13-0.17 A. That contamination is common to every arm, so `ft` vs `diff`
is still a fair comparison.

**CORRECTED -- I first wrote that the unkeyed instrument adds 0.13-0.17 A to this comparison and
so under-powers it by an order of magnitude. That took a CONTROL-pair figure and applied it to
the TRAINING pair, where the contamination is far smaller.** Computed properly from the reported
bias/sd decompositions, with SE(RMSE) ~ sd/sqrt(50):

| arm | RMSE | bias | sd | SE(RMSE) |
|---|---|---|---|---|
| 4nny/4nnx keyed (bp_r0) | 0.993 | 0.897 | 0.424 | **0.060** |
| 4nny/4nnx unkeyed (capeval zeroshot) | 1.019 | 0.841 | 0.575 | **0.081** |
| 7s7e/7s7f keyed | 0.298 | 0.201 | 0.221 | 0.031 |
| 7s7e/7s7f unkeyed | 0.569 | 0.216 | 0.526 | 0.074 |

The difference to be resolved is **0.013 A**. Against an unkeyed SE of 0.081 it is 6x
under-powered; against a keyed SE of 0.060, **5x under-powered**. On 4nny/4nnx unkeying shifts
the RMSE by only 0.026 A (it adds 0.388 A of noise sd in quadrature, but the bias moves the
other way and largely offsets it).

**So keying does NOT rescue this comparison -- it moves it from 6x to 5x under-powered. The
limiting factor is n=50, not the noise regime**, and my "order of magnitude" claim was wrong
both in size and in attribution.

### What DOES fix it: pair the arms, do not compare two RMSEs
Both keyed arms are sampled with the same seed and keyed on atom identity, so sample k of `ft`
and sample k of `diff` receive the SAME noise field. Their per-sample difference is therefore
paired, and the sampling noise common to both cancels -- the same device that made the training
trace able to resolve -0.21 A from 13 steps. Comparing two independently computed RMSEs throws
that pairing away. The keyed re-run's value is that it makes the paired arm-vs-arm comparison
possible at all, not that it lowers the noise floor.

This is also why `diff`'s training trace and its sampled result disagreed. The trace is keyed
(paired_training supplies the noise) and showed -0.21 A at sigma >= 4; the sampled evaluation is
unkeyed and showed +0.013 A. Those are two different instruments, not two different conclusions,
and I attributed the gap to the ladder-versus-attractor distinction without checking the noise
regime of either.

Jobs 3680472/3/5/6 re-evaluate all four arms keyed, which is the measurement that matches how
they were trained.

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

**RE-READ -- the shared-error dominance.**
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
