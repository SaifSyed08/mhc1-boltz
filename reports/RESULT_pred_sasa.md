# BANNER 2026-12-12 — THE 7CIS ROWS ARE INVALID; THE 7DYN RESULT STANDS

**Every 7CIS number in this file is withdrawn.** 7CIS's P6 burial figure is
**register-shifted by +1**, so 0.309 is a different residue, not P6
(`RESULT_epr_p6_burial.md:14`, `RESULT_p6_burial_predicted_engines.md:135-139`,
`RESULT_p6_per_deposit.md:33`).

This matters most where the file uses it as a **validation**: ":45-46" reads
"7CIS's truth is 0.309 and its prediction is 0.336, both inside 0.03", and
control 1 (:19) cites "7CIS 0.309" as evidence the pipeline reproduces the
crystal. **A pipeline agreeing with itself on the wrong residue is not a
validation.** Half of "the model gets the two phosphorylated structures almost
exactly right" rests on that row; what survives is the single record 7DYN
(truth 0.109, prediction 0.114).

**Not withdrawn:** the 7DYN and 7CIQ/7CIR rows, the atom-order reconstruction
check, and the finding that the engines place P6 as one default conformer. The
magnitude figures remain subject to the separate self-occlusion problem (see
STATUS), which is why only the *direction* of the exposure bias is quoted
elsewhere. Full conflict map: `INDEX_CONFLICTS.md` B2 and (b)3.

---

# What the model does with P6: one default conformer, measured

Computed 2026-12-07. `scripts/pred_sasa.py`, predicted coordinates from the LS6
dumps, same metric and atom set as the crystal measurement so the two tables are
directly comparable.

This is the claim that was withdrawn earlier the same day. It was withdrawn for
the right reason: accessibility had only ever been computed on crystals, so
"the model places Ser6 exposed" was an inference from a backbone deviation, not
a measurement. The predicted coordinates were on disk the whole time. Here they
are measured.

## The pipeline validates itself before reporting anything

Two controls, both printed with every run:

1. **The dump's own truth array is scored through the identical pipeline** and
   must reproduce the crystal figure. It does: 7CIQ 0.536 and 7CIR 0.944 to three
   decimals against the mmCIF calculation, and 7DYN 0.109 / 7CIS 0.309 on the
   pipeline's atom set. If this row were wrong, no prediction number would mean
   anything.
2. **The atom-order reconstruction is verified, not assumed.** The tokenizer walk
   is rebuilt from `data/processed/structures/<rid>.npz` and the reconstructed
   atom count must equal the dump's; superposing the npz coordinates onto the
   dump's truth must leave a residual under 0.01 A with a proper rotation. All
   eight record-checkpoint pairs give residual 0.0000 A, det +1.

The same atom set -- the dump's `resolved` mask intersected with the shared
SER/SEP names -- is used for truth and prediction, so a burial difference cannot
come from scoring different atoms. Checkpoints are named by directory, never
inferred.

## P6: the model predicts the phosphorylated conformation for all four

| record | P6 | phos? | truth | pretrained (3 samples) | mean | abrupt fine-tune | mean |
|---|---|---|---|---|---|---|---|
| 7CIQ | SER | no | 0.536 | 0.178 / 0.080 / 0.056 | 0.105 | 0.495 / 0.038 / 0.000 | 0.178 |
| 7CIR | SER | no | **0.944** | 0.673 / 0.439 / 0.121 | 0.411 | 0.106 / 0.035 / 0.017 | **0.052** |
| 7DYN | SEP | yes | 0.109 | 0.112 / 0.188 / 0.030 | 0.110 | 0.135 / 0.077 / 0.130 | 0.114 |
| 7CIS | SEP | yes | 0.309 | 0.473 / 0.482 / 0.160 | 0.372 | 0.376 / 0.420 / 0.213 | 0.336 |

**The model gets the two phosphorylated structures almost exactly right and the
two unphosphorylated ones badly wrong, in the direction of being too exposed.**

Under the fine-tune: 7DYN's truth is 0.109 and its prediction is 0.114; 7CIS's
truth is 0.309 and its prediction is 0.336. Both inside 0.03. Meanwhile 7CIR's
truth is 0.944 and its prediction is 0.052 -- the single largest error available
in this metric, 0.89 of a range that only spans 1.0, and it is an error of
predicting an exposed side chain where the crystal has a fully occluded one.

So the model is not confused about P6. It has learned one answer for P6, the
phosphorylated one, and applies it regardless of whether a phosphate is present.
**That is "one default conformer, blind to the modification", and it is now a
measurement rather than a hypothesis.**

This corroborates the "9 of 9 nearest 7DYN" finding through an independent
quantity. That result was a backbone RMSD argument about which deposited
structure a prediction resembles. This one is side-chain solvent accessibility at
a single position, computed from different atoms by a different method, and it
says the same thing: the di-phosphorylated conformation is what the model emits.
Two unrelated metrics agreeing is worth more than either alone.

## P4 is the control, and it is undramatic

| record | P4 | phos? | truth | pretrained mean | abrupt mean |
|---|---|---|---|---|---|
| 7CIQ | SER | no | 0.333 | 0.505 | 0.450 |
| 7CIR | SEP | yes | 0.487 | 0.592 | 0.554 |
| 7DYN | SEP | yes | 0.562 | 0.616 | 0.616 |
| 7CIS | SEP | yes | 0.483 | 0.480 | 0.447 |

At P4 the model is within 0.172 everywhere (largest: 7CIQ, truth 0.333 against pretrained 0.505) and the ordering is roughly
preserved. There is no collapse and no systematic exposure error. The P6 failure
is specific to P6, which matches the crystal result that phosphorylating P4 does
not expose P4, and rules out "the model is generally bad at modified residues" as
the explanation.

## Fine-tuning collapsed the accessibility spread, exactly as it did the RMSD

7CIR, the record where truth and prediction disagree most:

| checkpoint | samples | range |
|---|---|---|
| pretrained | 0.121, 0.439, 0.673 | **0.552** |
| abrupt fine-tune | 0.017, 0.035, 0.106 | **0.089** |

Pretrained sampled across more than half the full burial scale on this one
residue, and one of its three samples sits at 0.673, over two thirds of the way
to the crystal's 0.944. The fine-tune collapsed that to 0.089 and moved the whole
distribution to fully exposed.

This is the same shape as the backbone result -- pretrained spread 1.08 A on
7CIR, fine-tune 0.40 A -- in a quantity that shares no arithmetic with it. **Fine-
tuning did not create the preference; it removed the model's uncertainty about
it.** Here that is visible as the pretrained model still sometimes placing P6
substantially buried, and the fine-tune never doing so.

## Limits, which matter for how hard this is said

- **Three diffusion samples per record.** Every spread figure is three numbers.
  The pretrained 7CIR range rests on one sample at 0.673.
- **Four structures, two per phosphorylation state at P6.** The group separation
  is real but a perfect split of four points is not strong evidence on its own.
- **The denominator is conformation-dependent.** SASA(peptide alone) varies
  across records and between truth and prediction, so burial is a ratio of two
  moving quantities. A prediction that swings P6 out of the groove changes its
  own reference as well as its occlusion.
- **7CIS is a 9-mer**, so its P6 is a sequence-position match, not a verified
  structural register match.
- **Two checkpoints only.** The 15-checkpoint logged-row pattern supports the
  direction of the mean shift but says nothing about accessibility, which needs
  coordinates, and only these two dumps have them.

## What this changes

- The withdrawn claim is **reinstated in a stronger and narrower form**: not "the
  model places Ser6 exposed" as a general statement, but "the model predicts the
  phosphorylated P6 accessibility for all four structures, which is accurate where
  P6 is phosphorylated and wrong by up to 0.89 where it is not."
- **The SEP-to-SER swap is now a confirmation rather than the primary test.** It
  was going to be the experiment that decided whether the model is blind to the
  modification. This measurement already answers that, from data on disk, at zero
  compute cost. The swap is still worth running, because it tests the mechanism
  directly on identical backbones, but it is no longer load-bearing.
- **Best-of-N gains a second motivation.** Pretrained's 0.673 sample shows the
  buried conformation is not wholly outside the pretrained distribution at P6,
  even though the reranker ceiling analysis showed the backbone basin is not
  reached at three samples. Whether more samples bring both into reach is one job.
