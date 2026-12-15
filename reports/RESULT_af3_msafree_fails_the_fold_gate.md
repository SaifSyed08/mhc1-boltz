# The MSA-free AlphaFold 3 arm is invalid: it never builds the groove

Date: 2026-12-15, job 3682043 (cancelled after 18 of 44 records, 304 structures).

## The gate

```
MHC groove fold accuracy -- 180 alpha1/alpha2 CA, prediction vs deposit
model      fam       n   median    best
preds      sep18   304    15.22   10.30   <- ARM INVALID

GATE FAILED: worst median frame fit 15.22 A exceeds 5.0 A.
```

A correctly folded MHC fits under ~2 Å on this frame; Boltz-1 pretrained scores 0.263–0.814 Å
through the identical path. **AF3 run MSA-free scores 15.22 Å median. It did not build the
protein.**

## So the peptide numbers are meaningless, and are not reported as a finding

The first scoring pass gave peptide RMSDs of 20–44 Å, which would read as a spectacular
phospho failure. It is nothing of the kind: a peptide RMSD conflates "the groove is wrong"
with "the peptide is misplaced in a correct groove", and here it is entirely the former. No
claim about AF3 and phosphorylation can be made from this arm.

This is the second time the project has hit exactly this. `fold_fit_gate.py` exists because
the Protenix arm (job 3660583) completed rc=0 with 480 structures, scored 21–28 Å on peptides,
and turned out to have been run single-sequence — median 17 Å on the groove, individually
flawless structures of the wrong protein. AF3 has now reproduced that failure at 15.22 Å. The
gate did its job both times; the lesson is that it must be run BEFORE the peptide scorer, not
after a table has been produced.

## Why it happened, and it was a known trade

`af3_build_inputs.py` sets both `unpairedMsa` and `pairedMsa` to `""` by default, because LS6
compute nodes have no outbound network and the data pipeline is skipped with
`--run_data_pipeline=false`. That made the sweep cheap and self-contained — and put AF3 in a
regime it was never trained for, exactly as with Protenix
(`RESULT_protenix_msafree_fails.md`).

## The fix, and its cost

`--msa` inlines the ColabFold alignments already on disk. Rebuilt into
`runs/af3/inputs_msa`, with realised depths per chain:

```
zhao_msa  7ciq/7cir/7cis/7dyn  mod+nomod   [11745, 5397, 1]
epr_msa   7rzd/7s79/7s8a/7s8f  mod+nomod   [11745, 5397, 1]
```

Heavy chain 11745 rows, beta-2-microglobulin 5397, **peptide 1 row** — the peptide is a single
row in every regime this project has, so a depth arm varies only the MHC and b2m alignments.

**The coverage cost is real and limits the cross-model comparison.** Only the families with a
`*_msa.json` have alignments on disk: `zhao_msa` and `epr_msa`, 8 records. The 18-record
`sep18` family — which carries 4nny/4nnx, 3fqt/3fqu and the rest of the phosbench set — has NO
MSA variant, so it cannot be run in the valid regime without fetching alignments first, which
needs the login node and was not done today.

So the AF3 arm, as it stands, can cover the Zhao and EPR records only. That is the same
8 records the Protenix MSA arm covers, so the comparison is like-for-like where it exists —
but it does not reach the pairs the mechanistic work is built on.

---

## Confirmed: with MSAs, AF3 builds the groove essentially perfectly (job 3682302)

```
model       fam         n   median   best
preds_msa   zhao_msa   16     0.26   0.24

GATE PASSED: worst median frame fit 0.26 A.
```

**0.26 Å**, at the very best end of Boltz-1's own 0.263–0.814 Å range through the identical
path, against 15.22 Å MSA-free. The diagnosis is settled: the alignments were the entire
problem, not AF3, not the inputs, and not the native install. Inference cost 175.6 s for 3
seeds on the 40 GB A100 — the capacity question is closed too.

The MSA-enabled arm is therefore VALID and its peptide numbers are worth computing. Job
3682333 runs the 16 `zhao_msa` + `epr_msa` jobs in what is left of the GPU window; it will be
cut short by maintenance and resumes on resubmit, skipping finished records.

**The coverage limit stands unchanged and is the thing to fix next**: `sep18` has no
alignments on disk, so the valid AF3 arm still cannot reach 4nny/4nnx or 3fqt/3fqu.

## Status

* MSA-free sweep: **invalid, cancelled, not scored.**
* MSA-enabled probe on `zhao_msa`: job 3682302, submitted in the last of the GPU window.
* `protenix_score.py` gained `--sample-dirs-only` for the AF3 layout: AF3 writes
  `<job>/<job>_model.cif` as a duplicate of the ranked-best sample alongside
  `<job>/seed-N_sample-M/...`, and counting it would give one sample double weight, deflating
  the within-arm spread and perturbing the mod-vs-nomod distance per arm. The flag defaults
  off so published Protenix numbers reproduce bit-identically. Verified: n=15 per job, not 16.
