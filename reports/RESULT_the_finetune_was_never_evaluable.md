# The training data: phospho is 1.7%, TPO/PTR are absent, and EVERY phospho structure is in TRAIN

Saif's hypothesis: *"the training data doesn't have a sense of state-dependent
conformation? So more fine tune?"* Measured directly from the fine-tune's own
processed data (1084 structures, `data/processed/structures/*.npz`).

## What the data actually contains

| | |
|---|---:|
| structures in the processed pool | **1084** |
| containing SEP / TPO / PTR | **18 (1.7%)** |
| containing **TPO** | **0** |
| containing **PTR** | **0** |
| distinct peptide sequences | 688 |
| **sequences present in BOTH phosphorylation states** | **10** |

The ten paired sequences: `RQASLSISV`, `YLDSGIHSGA`, `GLLGSPVRA`, `RVASPTSGV`,
`RQASIELPSMAV`, `RQISQDVKL`, `REFSKEPEL`, `RRFSRSPIRR` (ours), `EPRSPSHSM`,
`LPASPAHQL`.

**So the hypothesis is half right.** Phosphorylation is vanishingly rare — 1.7%
— and **phosphothreonine and phosphotyrosine have literally never been seen.**
Our `tpo4` arm asks the model to build a residue type that is absent from the
training data *and* has no token. But the state-dependent contrast is **not**
absent: ten sequences appear in both states, eight of them outside our families.
The model has seen "same peptide, phosphate added, conformation changes" ten
times. Few, but not zero.

## The trap in "more fine tune"

| split | records | phospho-bearing |
|---|---:|---:|
| `manifest.json` (train) | 1013 | **18** |
| `manifest_test.json` (test) | 71 | **0** |

**Every single phospho structure is in TRAIN. The held-out set contains none.**

And specifically:

| | in train | in test |
|---|---|---|
| **7DYN** | **yes** | no |
| 7CIR, 7CIS, 7CIQ | **yes** | no |
| 7RZD, 7RZJ, 7S8A, 7S8E, 7S8F | **yes** | no |

**All nine structures of both target families are in the fine-tune's training
set.** So:

1. **Fine-tuning cannot be measured on this problem as currently set up.** There
   is no held-out phosphorylated structure. Any improvement on 7DYN is
   indistinguishable from memorising an answer the model was trained on.
2. **The existing negative result is stronger than I had credited.** Our earlier
   fine-tune made chi1 *worse* — on a structure it had been trained on. Failing
   to reproduce a target you were shown is a harder failure than failing to
   generalise to one you were not.
3. More epochs on the same split would produce a number that cannot be believed
   in either direction.

## What follows, and it is a sharper version of the hypothesis

The prescription is **not** more fine-tuning. It is, in order:

1. **Hold out phospho structures so the experiment becomes measurable.** There
   are 18. Four of them — `3fqr`, `3fqu`, `3fqx`, `5ieh` — sit in families
   unrelated to ours, with paired unmodified partners (`3fqn`, `3fqt`, `3fqw`,
   `5iek`) available as controls. Holding those out costs ~0.4% of the training
   data and turns an unmeasurable experiment into a measurable one. **Nothing
   else on this list is worth doing before this.**
2. **Give the state a channel to travel through.** Fine-tuning asks the model to
   learn a conditional on a variable that currently enters only through
   reference-conformer atoms, while the residue-identity channel says `UNK`
   (`RESULT_there_is_no_phospho_token.md`). Ten paired examples is a thin
   signal; ten paired examples delivered through the weakest available channel
   is thinner. The `type_only` variant — emit the parent's token with
   `is_standard=False`, keeping the per-atom tokens and the covalent bond graph
   — gives identity a channel without detaching the phosphate.
3. **Never quote a TPO or PTR result as evidence about phosphorylation.** Zero
   training examples of either. Anything the model does with them is
   extrapolation from SEP, and should be reported as such.

## Limits

- This is the *fine-tune's* processed pool, not Boltz-1's original pretraining
  corpus, which is far larger and not on this machine. Claims here are about
  **our fine-tuning**, not about what the base model ever saw. The base model's
  phospho exposure is unknown and unmeasured.
- "Phospho-bearing" counts a SEP/TPO/PTR anywhere in the structure, including
  the MHC heavy chain, not only the peptide.
- The paired-state count uses the shortest 8–12-residue chain as the peptide and
  one-letter-codes SEP→S, so it pairs by *unmodified* sequence, which is what
  the question asks.
- A correction worth recording: I first searched `manifest.json` for the strings
  SEP/TPO/PTR and got **0 of 1013**, which I nearly reported. The manifest schema
  carries only `chain_id`, `mol_type`, `cluster_id`, `msa_id`, `template_id`,
  `num_residues`, `valid` — no sequence and no modifications. It *could not*
  have contained the answer. The real count came from the structure files.
