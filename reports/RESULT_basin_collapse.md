# One answer per sequence

Two experiments, both run on already-collected dumps, no new compute.

Everything here is in the **groove frame**: MHC heavy chains superposed on each
other (276 shared CA for the RRFSRSPIRR family), peptides then compared where
they sit. No peptide is ever superposed on another peptide. Superposition
residuals are reported and the code refuses any fit worse than 3.0 A.

Scripts: `scripts/conditioning_test.py`, `scripts/basin_collapse.py`.

**Checkpoint provenance.** `conf_pre` is pretrained Boltz-1 with the confidence
head on, job 3625699 (verified: it is the only completed `conf_pre` job, and it
is the only dump carrying per-sample `pep_plddt`/`pep_pde`). It is **very
probably** evaluated single-sequence (`data.max_seqs=1`), but that part is **not
verified**: the only source is `scripts/confidence_test.py:8-12`, which is our
own prose asserting it, and `ls6_eval_val99.slurm:62` -- cited here in an
earlier version -- is about the confidence head, not alignment depth (the depth
knob is lines 59-60). `ls6_unfrozen.slurm:116` never echoes `EXTRA_ARGS` and no
run directory holds a config snapshot. The numeric support is strong: 1.134 A
matches 1.119 A on record for pretrained query-only (`RESULT_seed2.md:172`)
against 0.847 A for full MSA (`RESULT_round6.md:21`). See
`RESULT_run_to_run.md` for the same caveat. So "stock pretrained" below means stock weights with
no alignment, which is the correct baseline for an MSA-free fine-tune. The
separate `pretrained` dump is the same weights with a full MSA and scores 0.819
against 1.055 top-1 median. `conf_abrupt1` and `conf_abrupt1b` are both
`runs/ls6_msa_abrupt/last.ckpt` -- **the same fine-tune, run twice** -- and
`conf_fam2` is the same pretrained checkpoint as `conf_pre`, run twice. So the
four dumps are two models. The KRAS families were therefore predicted by the
fine-tune and QASQEVKNW by pretrained. See `RESULT_run_to_run.md`, which also
measures how far two runs of one checkpoint disagree.

## 1. Does the phosphate reach the output?

7CIQ / 7CIR / 7DYN are the **same peptide sequence** (RRFSRSPIRR) on the same
allele, differing only in phosphorylation state. So each pair is a controlled
single- or double-site perturbation, and the pair 7CIR vs 7DYN differs at
**P6 alone** -- the exact site in question.

Response ratio = (how far apart the two predictions are) / (how far apart the
two deposited peptides are). 0 means the model returns the same structure
whatever chemistry it is given; 1 means it moves as much as reality does.

| pair | differs at | deposited | predicted | ratio | vs sampling noise |
|---|---|---|---|---|---|
| **stock pretrained** ||||||
| 7CIQ / 7CIR | P4 only | 1.869 | 1.405 | 0.752 | 1.03x |
| 7CIR / 7DYN | **P6 only** | 2.549 | 1.650 | 0.647 | 1.21x |
| 7CIQ / 7DYN | P4 + P6 | 2.255 | 1.171 | 0.519 | 1.14x |
| **fine-tuned (conf_abrupt1)** ||||||
| 7CIQ / 7CIR | P4 only | 1.869 | 1.229 | 0.658 | 1.35x |
| 7CIR / 7DYN | **P6 only** | 2.549 | 0.598 | **0.235** | **0.99x** |
| 7CIQ / 7DYN | P4 + P6 | 2.255 | 1.149 | 0.509 | 1.26x |

Two things follow.

**The input is not dead.** Ratios of 0.52 to 0.75 mean the output does move when
the chemistry changes, so the phosphate is not discarded outright; a ratio near
0 would say that.

**This does not rule out inadequate chemical conditioning**, and an earlier
version of this report claimed it did. A weak response that is barely separable
from sampling noise is exactly what under-weighted conditioning looks like. All
these numbers establish is that the response is non-zero. Distinguishing
"conditioning too weak" from "conditioning fine, prior too strong" needs an
intervention -- amplifying or ablating the modified-residue features -- not this
measurement.

**But the movement is barely above sampling noise.** The last column divides the
between-chemistry displacement by the within-chemistry spread over 3 redraws of
the *same* input. Every value is between 0.99 and 1.35. Changing the chemistry
moves the answer about as much as asking the same question twice does. After
fine-tuning, the P6 case reaches **0.99x** -- phosphorylating P6 moves the
prediction *less* than resampling the identical input.

With 3 samples the noise floor is itself a 3-point estimate; the ratios are the
robust part, the noise comparison wants more draws.

## 1b. The phosphate is in the input, and it is not in the metric

`pep_len` from the metrics, against the peptide's 10 residues:

| record | modifications | pep_len | n_pep_ca |
|---|---|---|---|
| 7CIQ | none | 10 | 10 |
| 7CIR | P4 SEP | **19** | **9** |
| 7DYN | P4 + P6 SEP | **28** | **8** |
| 7CIS | P4 + P6 SEP (9-mer) | **27** | **7** |

SEP has 10 heavy atoms, and 9 + 10 = 19, 8 + 20 = 28 exactly. So **modified
residues are atom-tokenized rather than residue-tokenized**: 7DYN's peptide
enters as 28 tokens, not 10.

Two consequences.

**The information is present, emphatically.** The distinguishing feature is not
a subtle flag -- it nearly triples the peptide's token count. So "the model was
never given the difference" is not available as an explanation for this family.
Whether that representation is *handled* well is a separate question, and
atom-tokenized residues are a far rarer path through the network than standard
ones, which is a better conditioning hypothesis than anything above.

**The phosphorylated residues are excluded from the RMSD metric.** They
contribute no CA token, so `n_pep_ca` drops to 8 for 7DYN. Every `pep_rmsd` for
these records omits the exact residues the study is about -- 7DYN is scored on 8
of 10 positions, and the two missing ones are P4 and P6. This is the mechanism
behind the 8/10 and 9/10 coverage already noted; it is not missing density, it
is tokenization. It means the reassuring "7DYN is predicted well, 0.86 A" is
measured over the eight positions that were never in question, and the
`pep_rmsd_all` columns are not a tidiness fix but a prerequisite for any claim
about these records.

## 2. The movement goes to the wrong place

Each prediction against *both* deposited structures, groove frame, stock:

```
    pred(7CIQ) vs truth(7CIQ)  1.81      vs truth(7DYN)  0.93
    pred(7CIR) vs truth(7CIR)  1.88      vs truth(7DYN)  1.44
    pred(7DYN) vs truth(7DYN)  0.86
```

**Do not read 7DYN's 0.86 A as a success.** These are CA numbers, and 7DYN's CA
set excludes its two phosphorylated residues. Its phosphorus atoms are **2.57 A**
out of place and its all-atom peptide RMSD is 2.35 A, against a 1.28x generic
CA-to-all-atom inflation measured on unmodified 7CIQ in the same family. See
`RESULT_phosphate_placement.md` §1.

Given the **unphosphorylated** peptide, the model returns something twice as
close to the **phosphorylated** crystal as to its own. Same for 7CIR.

One reading is that the chemical signal arrives and a structural prior overrules
its direction. That is a hypothesis, not a result -- nothing here measures a
prior or shows it competing with anything. What is measured is that the output
moves, and lands in the wrong basin.

Fine-tuning deepens it rather than fixing it: `pred(7CIR)` moves from 1.44 to
**0.65 A** from the wrong crystal while its own truth recedes from 1.88 to 2.32.

## 3. It is not about phosphate at all

Same matrix over every group of records sharing a peptide sequence. `*` marks
each row's nearest deposited structure.

| family | n | checkpoint | deposited spread (A) | nearest own | attractor | penalty (A) |
|---|---|---|---|---|---|---|
| RRFSRSPIRR | 3 | stock | 1.87 – 2.55 | 1/3 | 7DYN, 3/3 | 0.66 |
| RRFSRSPIRR | 3 | conf_abrupt1 | 1.87 – 2.55 | 1/3 | 7DYN, 3/3 | 1.59 |
| **VVVGADGVGK** (KRAS G12D) | 3 | conf_abrupt1b *(= fine-tune)* | 0.39 – 1.51 | 1/3 | 7OW4, 3/3 | 1.16 |
| **VVVGAGGVGK** (KRAS WT) | 2 | conf_abrupt1b *(= fine-tune)* | 2.15 | 1/2 | 7OW3, 2/2 | 0.44 |
| QASQEVKNW | 2 | conf_fam2 *(= pretrained)* | 0.58 | 1/2 | 7R80, 2/2 | 0.14 |

"Penalty" is own-minus-nearest: how much worse the prediction scores against the
structure it was actually asked for.

**In all five groups the attractor is unanimous.** Every record in a family is
pulled to the same deposited entry, and only the attractor's own row is correct
-- 5 of 13 rows overall, which is what you get if the model emits one
conformation per sequence and the identity of the entry is discarded.

### CORRECTION (2026-12-07, after review): the KRAS rows are not failures

The paragraph that stood here claimed the collapse was general and that the
earlier TCR reading was unnecessary. **Both claims were wrong**, and the
reason is that I never checked what the model was given.

Deposited chain counts against model input (`n_protein_chains` in the metrics):

| record | chains deposited | TCR present | chains in model input |
|---|---|---|---|
| 7OW4 | 3 | no | 3 |
| 7OW6 | 7 | yes (203 + 246 res) | **3** |
| 7PB2 | 5 | yes (203 + 245 res) | **3** |
| 7OW3 | 3 | no | 3 |
| 7OW5 | 8 | yes (203 + 246 res) | **3** |

The TCR chains carry `valid: false` in the manifest and never reach the model.
So within each KRAS family the model input is **effectively** identical -- same
peptide sequence, same allele cluster, same three chains -- and the entries
differ only in a TCR the model never sees.

One correction: "identical" is exact for the **G12D** family (7OW4/7OW6/7PB2,
heavy chain 276 residues in all three) but not for the **wild-type** pair --
7OW3's heavy chain is **275** residues against 7OW5's 276, one C-terminal
residue short. Irrelevant to peptide conformation, but the blanket word was
wrong.

Predicting one conformation from one input is therefore **correct behaviour,
not collapse.** The "penalty" I tabulated for those rows is an irreducible
property of the benchmark, not a model defect: the task has co-deposited
entries with identical inputs whose peptides sit up to 2.55 A apart, so some
validation error cannot be removed by any model.

Worse for my framing, the direction is the opposite of what I wrote. In **both**
KRAS families the attractor is the **TCR-free** entry -- 7OW4 and 7OW3. A model
given no TCR predicting the unliganded conformation is exactly right, and that
is *evidence for* the TCR hypothesis I dismissed, not against it. The earlier
"8 of 9 VVVGADGVGK predictions land nearest 7OW4" observation stands.

**What survives.** Only the RRFSRSPIRR family is a genuine failure, because it
is the only family where the input does carry the distinguishing information:
the phosphate is in the sequence. There the model has what it needs and still
returns the wrong basin. The KRAS families are now the **control** that makes
that claim sharper -- where the input cannot distinguish the entries the model
behaves sensibly, and where it can, it does not.

So the honest count is one failing family (n=3, two unmodified sites against
one), not five. The generality claim is withdrawn pending families that differ
in input.

### Honest limits

- **QASQEVKNW is not evidence.** Its two crystals are 0.58 A apart and the
  penalty is 0.14 A, inside coordinate error. Counting it as a collapse is
  unfair. The load-bearing families are RRFSRSPIRR (1.87–2.55 A apart),
  KRAS WT (2.15 A) and KRAS G12D for the 7OW4-vs-rest split (1.41/1.51 A);
  within that family 7OW6 and 7PB2 are 0.39 A apart and should not be
  distinguished.
- 3 diffusion samples per record. Every spread and noise figure rests on 3
  values.
- 13 rows over 5 groups. The direction of the effect is consistent; the
  magnitudes are not yet precise.
- ~~`conf_abrupt1b` and `conf_fam2` have no provenance~~ -- **resolved**: they
  are reruns of the fine-tune and of pretrained respectively. See
  `RESULT_run_to_run.md`.
- Whether the attractor is simply the most "canonical" conformer for that
  sequence, or specifically what the training set contained, is untested.
- **Memorization, both stages.** The fine-tuning split is clean for this family:
  7CIQ/7CIR/7DYN share no peptide cluster with any of the 914 training records
  (checked against `manifest.json` cluster ids). Pretraining is also clean by
  release date -- Boltz-1 trains on PDB released before 2021-09-30, and all
  three were released 2022-03-09, inside Boltz-1's own validation window
  (2021-09-30 to 2023-01-13). So neither stage saw them. This was an open hole
  in the first version of this report, which only checked the fine-tune.
  Residual risk: a close homolog could sit in Boltz-1's pretraining set under a
  different sequence cluster, which I cannot check from here.
- Nothing here measures a prior, a conditioning strength, or a competition
  between them. Every mechanistic sentence in this report is a hypothesis; the
  measurements are the ratios, the directions and the token counts.

## 4. What this makes worth running

The collapse framing changes which experiment is decisive. Not "is there enough
sampling" but "is the model's distribution conditioned on the entry at all".

1. **Does the attractor equal the training structure?** Check whether 7DYN,
   7OW4 and 7OW3 are in each checkpoint's training split, or have close
   homologs there. If yes, this is memorization of one conformer per sequence.
   If no, it is a genuine canonical-form prior. Cheap -- no GPU, just the split
   manifests -- and it separates two very different papers.
2. **Best-of-N at the family level**, not the record level. The question is not
   whether N draws reach a given truth, but whether the *set* of draws ever
   covers more than one deposited conformer. If 100 draws for 7CIR never leave
   the 7DYN basin, no rescorer helps and the fix is conditioning, not scoring.
   This is also the cleanest discriminator against the DeepRank direction.
3. **Matched-model check.** Run the same matrix for Protenix and AF3 on one
   family. If they share the attractor, it is a property of the data and the
   architecture family; if each has a different attractor, it is a training
   artifact. One number per row, so it is cheap to read.
4. **Physics on the two crystals.** Before asking whether physics improves
   predictions, ask whether any energy function separates the deposited
   conformers at all -- score 7CIR's and 7DYN's own peptides in their own
   grooves. If a scorer cannot tell the two *experimental* structures apart, it
   cannot rescue a collapsed sampler, and that kills the rescoring direction
   without spending a GPU hour.

Item 1 is the bottleneck: it decides whether the result is "memorizes one
conformer" or "has a canonical-form prior", and until it is settled the
mechanism sentence cannot be written. It needs the training split manifests.

## Verified figures

Conditioning: as tabulated, `scripts/conditioning_test.py`, groove residual
0.478 A for the 7CIQ/7DYN fit, 276 shared MHC CA, 10 shared peptide CA.
Basin matrices: `scripts/basin_collapse.py`, run 2026-12-07 on
`~/work/ls6-pull/eval_val99/{conf_pre,conf_abrupt1,conf_abrupt1b,conf_fam2}`.
Deposited-vs-deposited and predicted-vs-deposited matrices printed in full by
the script; rerun to regenerate.
