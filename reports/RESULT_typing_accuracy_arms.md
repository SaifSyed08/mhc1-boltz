# Parent typing does not improve accuracy on the eval path, and the identity contrast is ~0.01 Å

**Status:** result. n = **7 paired records**, with a bit-identical 92-record null
channel. Jobs 3667892 / 3667893 / 3667894, each COMPLETED in ~20 min, exit 0:0.

This is the accuracy arm the project has owed itself since the geometry work. It
answers a different question from `RESULT_typing_four_arms.md` and it answers it
in the opposite direction, which is the point of running it.

## Read the n before the numbers

| split | records | phosphorylated |
|---|---:|---:|
| `validation_ids.txt` | 99 | **7** |
| `test_ids.txt` | 71 | **0** |
| `train_ids.txt` | 914 | 11 |

The test split contains **no** phosphorylated record, so it cannot be used at
all. The signal lives in 7 paired records. The other 92 are hard-linked by
`retype_processed.py` and byte-identical across arms. Any sentence that says "99
records" about this result is wrong.

## The three arms

| arm | dataset | SEP typed as |
|---|---|---|
| `off` | `data/processed` | per-atom, `res_type` UNK |
| `treatment` | `data/processed_typed_treatment` | SER, `is_standard` True |
| `sham` | `data/processed_typed_sham` | TRP, `is_standard` True |

`retype_processed.py` rewrote 18 records / 20 residues and hard-linked 1,066,
verifying on read-back that atoms and coordinates stay byte-identical and that
every retyped residue reads as the intended parent with `atom_center` on CA.

Each arm needed its own config file. The obvious route —
`EVAL_EXTRA="data.datasets.0.target_dir=..."` — cannot work:
`boltz-src/scripts/train/train.py:110` does a plain
`OmegaConf.merge(raw_config, args)` with no hydra override grammar, so the
dotlist key `datasets.0` is parsed as a DictConfig and the merge dies with
`Cannot merge DictConfig with ListConfig`. Jobs 3667759–61 all failed that way
in under four minutes. A list element is unreachable from the command line on
this path.

## The null channel, first

```
  metric         max |off-trt| max |off-sham|  n nonzero
  pep_rmsd           0.0000     0.0000          0
  groove_rmsd        0.0000     0.0000          0
  ca_rmsd            0.0000     0.0000          0
  pep_internal       0.0000     0.0000          0
```

**Bit-identical on all 92 hard-linked records.** The run is deterministic, so
every nonzero difference below is caused by the retyping and by nothing else.
This is a much stronger control than the Mol-1 work had — there the sampler's
own seed-to-seed range was 0.019–0.107 Å and swallowed most of the effects.

## Peptide RMSD, median over 3 diffusion samples

```
    record       off     treat      sham    trt-sham     off-trt   n_SEP
    7cir      2.1685    2.4304    2.3778     +0.0526     -0.2619     1
    7cis      0.5687    0.8587    0.9653     -0.1066     -0.2900     2
    7dyn      0.9223    1.6329    1.7417     -0.1088     -0.7106     2
    7rzj      0.5167    0.4627    0.4953     -0.0326     +0.0540     1
    7s7f      0.3791    0.5206    0.5409     -0.0203     -0.1415     1
    7s8a      0.9190    0.7790    0.7664     +0.0126     +0.1400     1
    7s8e      0.8867    0.7370    0.7339     +0.0031     +0.1497     1
                                             -0.0203     -0.1415   <- median
```

**1. Typing the residue makes the peptide worse, not better.** `off → treatment`
is negative on 4 of 7 records, median **−0.14 Å**. On whole-complex CA RMSD it is
negative on 6 of 7. Parent typing is not an accuracy win on this path.

**2. The penalty is concentrated in the doubly-phosphorylated records.** 7CIS and
7DYN carry two SEP each and are the two largest regressions, −0.29 and −0.71 Å.
Among the five singly-phosphorylated records the median is **+0.054 Å** — 3
better, 2 worse, i.e. neutral. The cost scales with how many residues get
retyped. n = 2 and n = 5, so this is a direction, not a rate.

**3. Correct identity beats wrong identity, consistently in sign and trivially
in size.** `treatment → sham` favours treatment on 4/7 for peptide RMSD, 5/7 for
groove RMSD and **6/7** for whole-complex CA RMSD, but the median is **−0.010 to
−0.020 Å**. That is an order of magnitude smaller than the penalty for typing at
all. So: given that you have decided to type the residue, typing it correctly is
better than typing it wrong — and the decision to type it is itself the costly
one.

```
  ca_rmsd   treatment beats sham on 6 of 7   median trt-sham -0.0103
            treatment beats off  on 1 of 7   median off-trt  -0.0329
```

## Why this does not contradict the geometry result

`RESULT_typing_four_arms.md` found typing takes broken peptide bonds from 22/60
to 1/60 on the **predict** path. This arm finds typing costs 0.14 Å of peptide
accuracy on the **eval** path. Both can be true because they are different
channels, and `retype_processed.py`'s header says why in advance:

- **There is no OXT in the preprocessed data.** A deposited SEP carries exactly
  `N CA CB OG C O P O1P O2P O3P`. The spurious terminal oxygen is introduced at
  parse time from the CCD monomer template and is absent here. So this arm
  isolates the **naming channel alone**, with no leaving-atom defect to repair.
  The geometry gain on the predict path came from repairing that defect; there is
  nothing here for it to repair.
- `is_standard=True` does not only change identity. It moves the residue from
  per-atom to per-residue tokenization at the same moment, which is what the
  geometry arms wanted and is plausibly what costs accuracy here. **v1.0.0
  cannot separate them**, which is the same limitation already recorded in
  `RESULT_typing_four_arms.md`.

The combined, honest statement: **parent typing repairs the geometry of the
modified residue and does not improve — slightly harms — where the peptide is
placed.** That is a dissociation, and it is the one the prep doc predicted in
advance under "a dissociation we can predict in advance, in both directions".
The predicted direction was backbone-valid / local-chemistry-worse; what came
out is local-geometry-valid / placement-slightly-worse. Close enough in shape to
be worth saying, and different enough in detail that it should be reported as
what happened rather than as a confirmed prediction.

## Known weakness, not fixed

The frame. `const.ref_atoms["SER"]` is `N CA C O CB OG` while the stored atom
order for SEP is `N CA CB OG C O ...`, and the featurizer builds the protein
frame by position — so a typed residue yields the frame (N, CA, CB) rather than
(N, CA, C). That is wrong. It is inert here because frames are consumed only by
`model/loss/confidence.py` and this config sets `confidence_prediction: false`,
which was verified before the arms were run. **If anyone turns confidence on,
these datasets are not safe**: the residue's atoms must be reordered first, with
a full index remap of bonds, coords, `atom_center` and `atom_disto`.

Whether that mis-framing also contributes to the 0.14 Å penalty cannot be
answered from these three arms. It would need a fourth arm with the atoms
reordered, and that is real new code on the path that has broken most often in
this project.

## Whole-set lDDT, for completeness only

The config reports `lddt.protein_protein` over all 99 records, where the 7
phospho records are 7% of the weight — a change on them is diluted ~14×. The
numbers are in `runs/eval_val99/typed_*/val_state_epoch000_step00000.json` and
should not be used as the headline for this experiment.

## Reproduce

```
python3 scripts/retype_processed.py --src data/processed \
    --dst data/processed_typed_treatment --mode treatment
python3 scripts/retype_processed.py --src data/processed \
    --dst data/processed_typed_sham --mode sham
for arm in off treatment sham; do
  sbatch --export=ALL,EVAL_CKPTS="typed_$arm:data/assets/boltz1_conf.ckpt",\
EVAL_CONFIG="../configs/mhc1_eval_typed_$arm.yaml",BOLTZ_SEED=42 \
    scripts/ls6_eval_val99.slurm
done
python3 -I scripts/typing_accuracy_arms.py
```
