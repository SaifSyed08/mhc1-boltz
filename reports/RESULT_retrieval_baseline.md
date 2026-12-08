# The model is doing real work, and the right backbone is already in the PDB

Computed 2026-12-08. `scripts/retrieval_baseline.py`, run on LS6 over all 99
validation records and all 914 training donors. No GPU.

## 0. Summary

Three results, in order of how much they change what we should do next.

1. **The model is not template lookup.** Honest sequence-based retrieval scores
   **2.102 A** mean on the canonical 8-10mer records; the fine-tune at matched
   depth scores **0.869 A** on the same 93 records. The model beats it by
   **1.233 A**. The worry that a predictor at 0.87 A might be sitting inside a
   trivial retrieval baseline is **refuted**.
2. **But an unachievable retrieval oracle beats every model we have.** Choosing
   the best training donor *with knowledge of the answer* gives **0.567 A** on
   the same 93 records, against the fine-tune's 0.869 A. The model beats that
   oracle on only **18 of 93** records. So for roughly four records in five,
   **some single peptide backbone already in the training set, transplanted with
   no modelling whatsoever, is closer to the truth than the model's
   prediction.**
3. **And sequence identity does not find it.** The oracle donor's peptide
   identity to the query is a median of **0.11** and a mean of 0.21, with zero
   of 99 at identity 1.00 and only 4 at 0.8 or above. Restricting donors to at
   most 0.50 identity moves the oracle from 0.954 to **0.967 A** -- essentially
   nothing. The oracle is therefore **not a leakage artefact**, and peptide
   backbone conformation in a class I groove is close to independent of peptide
   sequence identity.

(3) explains (1) and (2) together: the right backbone exists, and sequence
similarity is the wrong key to look it up with.

## 1. Method

For each validation record, for each training record with a peptide of the
**same length**: superpose the donor's alpha1/alpha2 CA atoms (first 180
residues of the heavy chain) onto the query's, carry the donor's peptide across
under that transform, and score peptide CA RMSD against the query's deposited
peptide. The peptide is never superposed on anything -- it is moved by the
groove's transform and measured where it lands, the same groove frame
`src/peptide_rmsd.py` uses, so these numbers are on the same scale as every
other peptide RMSD in `reports/`.

Three selection rules:

| baseline | donor chosen by | achievable? |
|---|---|---|
| `nearest_peptide` | highest peptide sequence identity, groove identity breaking ties | **yes** -- uses only the query sequence |
| `nearest_groove` | highest alpha1/alpha2 identity, peptide identity breaking ties | **yes** |
| `oracle_retrieval` | lowest resulting RMSD, i.e. with knowledge of the answer | **no** -- it is the ceiling on any retrieval method |

`X` (a modified residue) never matches in the identity function. Treating it as
a wildcard would make a phosphopeptide identical to its unmodified twin, which
is the one distinction this project exists to study.

## 2. The three-way picture

Mean peptide CA RMSD, all on the **same 93 canonical 8-10mer records**, checked
mean-to-mean by `scripts/claim_checks.py`:

| | mean (A) |
|---|---|
| irreducible deposited floor (on its own 26 records) | 0.450 |
| **`oracle_retrieval`** -- best training backbone, chosen knowing the answer | **0.567** |
| **fine-tune `abrupt_mr`**, matched depth | **0.869** |
| fine-tune `taper_mr`, matched depth | 0.872 |
| **pretrained `pre_mr`**, matched depth | **1.628** |
| `nearest_groove` -- same allele, any peptide | 1.900 |
| **`nearest_peptide`** -- honest sequence retrieval | **2.102** |

All 99 records, including the 12-, 16- and 20-mers:

| | mean (A) | median (A) | under 1 A |
|---|---|---|---|
| `nearest_peptide` | 2.450 | 1.302 | 35/99 |
| `nearest_groove` | 2.238 | 1.307 | 38/99 |
| `oracle_retrieval` | 0.954 | 0.519 | 86/99 |
| `abrupt_mr` (fine-tune) | 0.962 | -- | -- |
| `taper_mr` (fine-tune) | 0.943 | -- | -- |
| `pre_mr` (pretrained) | 1.867 | -- | -- |

The all-99 retrieval numbers are badly inflated by three records with almost no
same-length donors -- the 12-mer at 10.57 A, the 16-mer at 11.82 A and the
20-mer at 19.37 A (that last is a receptor fragment, not a peptide). **Quote the
93-record canonical row.** The all-99 row is included only so the inflation is
visible rather than hidden.

### The model number used here, and why

`pep_rmsd` **averaged over the diffusion samples**, not best-of-N. Retrieval
produces exactly one structure with no selection step, so the comparable model
quantity is the expected error of a single draw. Using best-of-3 would compare a
selected model against an unselected baseline.

## 3. The oracle is not leakage

| | all donors | donors with peptide identity <= 0.50 |
|---|---|---|
| `nearest_peptide` mean | 2.450 | 2.359 |
| `nearest_groove` mean | 2.238 | 2.253 |
| `oracle_retrieval` mean | **0.954** | **0.967** |
| `oracle_retrieval` under 0.5 A | 47/99 | 44/99 |

Oracle donor peptide identity to the query: median **0.11**, mean 0.21, `>=0.8`
on 4 of 99, exactly 1.00 on **0 of 99**.

So the oracle is not quietly retrieving the same peptide. It is retrieving an
unrelated peptide whose backbone happens to sit the same way. That is consistent
with HLA3DB (*Nat Commun* 14, 2023, doi:10.1038/s41467-023-42163-z)
characterising the class I peptide backbone landscape as roughly 35 discrete,
largely allotype-independent configurations: there are few shapes, many
sequences map onto each, and sequence identity is a poor index into them.

`nearest_peptide` stratified by the chosen donor's identity shows the same thing
from the other side -- the 0.60-0.80 band (n=3) does best at 0.450 A median
while the identity-1.00 band (n=7) sits at 1.610 A median. **Higher peptide
identity does not buy a better backbone.**

## 4. What this changes

**It refutes the strongest objection to the project's accuracy axis.** A
reviewer asking "is your 0.87 A just template lookup?" now has an answer with a
number: no, lookup gets 2.10 A, and lookup is 1.23 A worse.

**It reframes the rescoring question completely, and from a direction the
best-of-N run cannot see.** `reports/RESULT_reranker_ceiling.md` showed that a
perfect reranker over the model's own three samples buys only 0.167 A mean, and
concluded that rescoring is not where the headroom is. That conclusion was about
*the model's own samples*. This result says there is **0.30 A of headroom below
the best model** available from a pool the model never draws from -- the training
deposits. The right backbone is already in the PDB for four records in five; what
is missing is a way to select it.

Those two facts together point somewhere specific: not a rescorer over Boltz's
diffusion samples, and not more diffusion samples either, but **a retriever
whose key is something other than peptide sequence identity** -- a structural or
learned index over the ~35 backbone configurations -- with the model or a scorer
choosing among retrieved candidates. That is a concrete, cheap, GPU-free line of
work and it is not what the project was about to do next.

**It does not say the model is memorising.** The oracle requires the answer. The
honest retrieval baselines are far worse than the model. Both things are true at
once and neither is the whole story.

## 5. Caveats, stated before anyone asks

- The oracle is an oracle. 0.567 A is **not** an achievable score; it bounds
  retrieval methods from below the way the deposited floor bounds predictors.
- Same-length donors only. CA correspondence is undefined across lengths, so the
  12-, 16- and 20-mer records have 16, 1 and 1 candidate donors respectively and
  their retrieval numbers are meaningless. Hence the 93-record canonical subset.
- Rigid-body transplant, no sidechain or backbone relaxation. A real retrieval
  method would relax, so these numbers are if anything pessimistic for
  retrieval -- which makes (1) a conservative conclusion and (2) a conservative
  bound.
- Superposition uses alpha1/alpha2 only. A donor from a different allele can have
  a systematically shifted groove; `nearest_groove` is the control for that and
  it lands between `nearest_peptide` and the model.
- The fine-tune-vs-pretrained gap here (1.628 to 0.869, unclustered mean over 93
  records) is **much larger** than the peptide-clustered median difference of
  0.25-0.31 A that `reports/RESULT_epr_family.md` reports. These are different
  statistics on different resampling units and they are not interchangeable. Do
  not quote 0.759 A as the fine-tuning gain.

## 6. Reproduction

```
ssh ls6; cd $WORK/mhc1-boltz
python3 -I scripts/retrieval_baseline.py --json-out /tmp/retrieval_all.json
python3 -I scripts/retrieval_baseline.py --max-donor-identity 0.5
```

The mean-to-mean comparison against each checkpoint goes through
`scripts/claim_checks.py::check_comparable`, which refuses a mean-against-median
comparison and refuses two non-identical record sets.
