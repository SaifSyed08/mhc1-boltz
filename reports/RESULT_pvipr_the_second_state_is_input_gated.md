# RESULT: pVIPR — the model never produces the second state from the identical input, but citrullination unlocks it

Date: 2026-12-17. Author: saifsyed08.
Executes `reports/PREREG_pvipr_coverage_and_calibration.md` (committed `4956f7c`,
before the job ran). Job 3691074, pretrained `zeroshot_4nny-4nnx_s20261214`
(= `boltz1_conf.ckpt`), keyed noise, 13 records × 50 samples = 650.
Analysis: `scripts/analysis/pvipr_coverage.py`.

## Headline

**P(second state) = 0 of 450 across the nine unmodified records, where the
crystals say ≈ 0.50.** The same model produces the second state readily — 118
times — but only for the four citrullinated records. The state the model reaches
is gated by the molecular input, and for the identical-input equilibrium it never
reaches the second branch at all.

## R1/R2 — per record (the pooled number is confounded; see below)

Reference states are the two altloc branches of 1ogt (0.50/0.50 occupancy),
which differ only at peptide positions 3–7. Separation 2.191 Å.
**Self-check: 1ogt's own truth lands on altloc A at 0.000 Å**, as it must.

| pdb | study | peptide | n | nearer S2 | P(S2) | Jeffreys 95% | min→S1 | min→S2 | valid |
|---|---|---|---|---|---|---|---|---|---|
| 1of2 | Hulsmeyer04 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.267 | 2.120 | 10 |
| 1ogt | Hulsmeyer04 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.225 | 2.102 | 8 |
| 5def | Loll16 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.362 | 2.052 | 3 |
| 5deg | Loll16 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.346 | 1.895 | 2 |
| 5ib1 | Ziegler17 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.225 | 2.102 | 8 |
| 5ib2 | Ziegler17 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.225 | 2.103 | 9 |
| 5ib3 | Ziegler17 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.225 | 2.100 | 8 |
| 5ib4 | Ziegler17 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.225 | 2.103 | 8 |
| 5ib5 | Ziegler17 | unmod | 50 | 0 | 0.000 | [0.000, 0.049] | 0.268 | 2.120 | 10 |
| **3b3i** | Hulsmeyer08 | **mono-CIR** | 50 | **32** | **0.640** | [0.502, 0.762] | 0.832 | 0.703 | 2 |
| **3b6s** | Hulsmeyer08 | **mono-CIR** | 50 | 1 | 0.020 | [0.002, 0.090] | 0.383 | 1.319 | 2 |
| **3dtx** | Beltrami09 | **di-CIR** | 50 | **45** | **0.900** | [0.795, 0.961] | 0.641 | 0.538 | 1 |
| **3hcv** | Beltrami09 | **di-CIR** | 50 | **40** | **0.800** | [0.674, 0.892] | 0.865 | 0.738 | 1 |

**The pooled 118/650 = 0.1815 [0.1534, 0.2126] must not be read as the
calibration estimate.** The pre-registration asked for it, and it lands
suspiciously close to the 0.22 training-target frequency — but it is a mixture of
two peptide chemistries with opposite behaviour, and the resemblance is a
coincidence of mixing proportions. The honest split:

| peptide | records | samples | P(S2) |
|---|---|---|---|
| unmodified RRKWRRWHL | 9 (4 studies) | 450 | **0/450 = 0.000** |
| mono-citrullinated | 2 (1 study) | 100 | 33/100 = 0.330 |
| di-citrullinated | 2 (1 study) | 100 | 85/100 = 0.850 |

Against the pre-registered expectations, **for the unmodified set only**:
crystal equilibrium (0.50) **excluded**, training-target frequency (0.22)
**excluded**, single-answer predictor (0.00) **consistent**.

## R3 — bimodality

Three of four citrullinated records are bimodal (3b3i 0.36/0.64, 3dtx 0.10/0.90,
3hcv 0.20/0.80). **All nine unmodified records are unimodal on S1.** So the model
is capable of returning a two-basin ensemble; it just never does so for the input
whose crystals demand one.

## The three failure modes, now distinguished on two independent systems

| | representation | conditioning | probability |
|---|---|---|---|
| **7CIR / 7DYN** (phospho) | **works** — 31/200 | **works** — P(7CIR state) 0.155 vs 0.000 by input, Fisher p = 2.6e-10 | **broken** — 0.155 where truth ≈ 1 |
| **pVIPR unmodified** | **fails from this input** — 0/450 | **works** — citrulline moves it from 0.00 to 0.85 | **broken** — 0.000 where truth ≈ 0.50 |

**Conditioning is not the defect.** It is present and strong on both systems: the
model changes its state distribution sharply in response to the molecular input,
including to a single citrulline.

**Representation is input-conditional, which is the finding.** The second pVIPR
basin is plainly inside the model — it is produced 118 times, at up to 0.538 Å
from S2 — but it is unreachable *from the unmodified sequence* in 450 draws. So
"can the model represent the alternative conformation" has no input-free answer.
The earlier framing, including my own, assumed it did.

**Probability is broken on both**, in the same direction: too little mass on the
state the crystal favours.

## What this does not establish

- **No generalisation claim.** All 13 records are in this project's `train_ids`
  and all are pre-cutoff, so this is a maximal-exposure test. Stated in the
  pre-registration before the run.
- **0/450 bounds this sampler at this N.** It does not show training cannot
  recover the mode — the same standing limit as the basin pre-registration.
- **Effective independence is 5 studies, not 13 records**, and within the
  unmodified set there are only ~4 distinct inputs (1ogt/5ib1–5ib4 share one
  heavy-chain sequence, 1of2/5ib5 another, 5def and 5deg one each).
  *Checked:* those records are nonetheless genuine independent draws — predictions
  differ by 1.1–2.1 Å max between them — so this is not one measurement repeated.
  Their min→S1 agreeing to three decimals (0.225) instead reflects a very sharp
  reproducible mode with ~2 Å sample scatter around it.
- **3b6s (mono-CIR, P(S2) = 0.02) breaks the chemistry story** and is not
  explained. It differs from 3b3i at heavy-chain 116 (Asp vs His). n = 1 each; not
  interpreted.
- **Validity is poor throughout.** Fully valid (covalent gate AND no non-bonded
  contact < 2.2 Å) is 1–10 of 50 per record, worst on the citrullinated records
  (1–2 of 50). The S2 successes rest on few valid structures.

## A scoring error this run exposed, and the guard added

The first run of this analysis reported **P(S2) = 650/650 = 1.000, every record
unimodal on S2** — produced by applying the groove's seqid→position offset (+1) to
the peptide, where the correct offset is −1. Both encode "position = seqid − 1";
one is a lookup *into* the reference and the other *out of* the dump, so they add
and subtract respectively. The groove-fit guard did not catch it because the
groove frame was right; only the magnitudes (5–6 Å from both references, against
a model that reaches ~1 Å) showed it was wrong.

`pvipr_coverage.py` now **hard-asserts** that the reference record's own truth
reproduces altloc A to < 0.5 Å, and refuses to score otherwise. That check returns
0.000 Å and would have failed instantly on the broken version.

**Reproduce:**
```
python scripts/analysis/pvipr_coverage.py \
  --arm capeval_zeroshot_4nny-4nnx_s20261214_keyed_pvipr \
  --ref <ref_1ogt.json> --records 1of2,1ogt,3b3i,3b6s,3dtx,3hcv,5def,5deg,5ib1,5ib2,5ib3,5ib4,5ib5
```
