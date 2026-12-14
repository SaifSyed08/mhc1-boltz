# Boltz-1 connection repair and matched validation

**Keep the input fix. The conformational problem remains open.** Correcting the atom and chain indices restored 24 peptide links in the benchmark and eliminated all 12 export errors. It did not recover the two large post-cutoff changes. Both had zero matched draws passing the bond screen before and after repair. The controls also moved slightly more after repair.

## What changed in the predictions

The primary comparison is the original keyed-noise arm of job 3675718 against the corrected LS6 run 3675869. The latter completed 21 records in 11 min 17 s on one node with exit code 0. The input directory was the only change to the evaluation YAML. Both used the same Boltz-1 confidence checkpoint for structure prediction, seed 20261208, 3 recycles, 200 diffusion steps, up to 2,048 MSA rows and 10 draws per record. The newer checkout also had an atom-typing patch installed, explicitly switched off. All nine records with unchanged features produced bit-identical prediction arrays. All twelve changed records produced different predictions. Atom order and reference arrays agreed throughout. I used the saved coordinates for scoring and independently reproduced the repository’s bond-screen and displacement results. The job also emitted a warning about an unupdated aggregate metric, which was not used here.

| Endpoint | Before | Repaired |
|---|---:|---:|
| All samples passing the bond screen | 104/210 | 110/210 |
| Modified samples passing the bond screen | 37/110 | 43/110 |
| Out-of-range C–N links next to a modification | 78/240 | 68/240 |
| Other out-of-range C–N links in those peptides | 39/690 | 34/690 |
| Out-of-range phosphate attachments | 4/120 | 3/120 |
| Samples passing the expanded geometry screen | 71/210 | 78/210 |
| Median of 21 per-record median peptide Cα RMSDs | 0.620 Å | 0.620 Å |
| Median of 11 modified-record median Cα RMSDs | 0.701 Å | 0.692 Å |
| Mean Cα RMSD over 110 modified samples | 0.828 Å | 0.836 Å |
| Individual predictions above 2 Å | 22/210 | 22/210 |

**Three low-motion controls account for the entire net gain of six passing draws.** The modified members 7RZJ, 7S7F and 7S8A rose from 14/30 to 20/30. Across the four modified members of the large-change pairs, the count fell from 8/40 to 7/40. An additional gain in 3FQU offset that loss.

Across all eleven modified records, four gained passing draws, one lost a draw, and six tied. The two-sided sign test on five non-ties gives p = 0.375, descriptive given repeated families. Seven of eleven modified records had a higher median RMSD after repair. The median of those eleven paired changes was +0.003 Å. The improved median across records and the worse median paired change answer different questions. There is no demonstrated accuracy gain or equivalence. These 21 records overlap dataset splits and cannot stand in for the project's 99-record evaluation.

The bond screen requires every peptide C–N link to fall within 1.20–1.45 Å and every phosphoserine O–P attachment within 1.35–1.75 Å. The additional exploratory screen flags peptide Cα handedness reversals, omega angles more than 30° from either cis or trans, and any peptide–receptor heavy-atom distance below 2 Å. All 21 deposited references passed using resolved atoms. In the repaired predictions, 78/210 had a close interface contact, two peptide links were severely twisted, and one Cα changed handedness. These counts can overlap. They are limited geometric checks, not a full [stereochemical validation](https://molprobity.lbl.gov/help/).

## Did the predicted motion match the experiment?

I aligned each sample and both crystals to one common heavy-chain frame using shared resolved Cα positions among the first 180 residues. I then subtracted the two predicted peptide Cα positions at every site and averaged these vectors across draws. **Change error** is the RMS difference between this mean vector and the experimental displacement. A prediction of no motion has error equal to the crystal shift. A larger predicted shift can still have a worse error if its direction is wrong.

The table uses all draws for diagnosis, including bond-screen failures. The last column counts paired indices passing the screen in both states. A zero leaves the valid-only result undefined. Pre and post denote the release era relative to the training cutoff.

| Pair | Era | Crystal shift Å | Predicted shift Å, before → after | Change error Å, before → after | Passing pairs, before → after |
|---|---|---:|---:|---:|---:|
| 4NNY/4NNX | pre | 1.698 | 1.013 → 1.000 | 0.896 → 0.902 | 2 → 2 |
| 7CIQ/7CIR | post | 1.843 | 0.507 → 0.518 | 1.957 → 1.964 | 0 → 0 |
| 7CIQ/7DYN | post | 2.314 | 0.236 → 0.218 | 2.363 → 2.382 | 0 → 0 |
| 4NO0/4NO2 | pre | 2.540 | 0.278 → 0.284 | 2.472 → 2.453 | 2 → 2 |
| 7RZD/7RZJ | post | 0.084 | 0.307 → 0.360 | 0.304 → 0.355 | 5 → 6 |
| 5IEK/5IEH | pre | 0.114 | 0.383 → 0.454 | 0.399 → 0.467 | 1 → 1 |
| 7S7E/7S7F | post | 0.143 | 0.150 → 0.166 | 0.232 → 0.251 | 4 → 7 |
| 3FQW/3FQX | pre | 0.145 | 0.235 → 0.241 | 0.240 → 0.238 | 4 → 4 |
| 7S8F/7S8A | post | 0.290 | 0.307 → 0.359 | 0.442 → 0.493 | 5 → 7 |
| 4NO5/4NO3 | pre | 0.504 | 0.280 → 0.274 | 0.372 → 0.374 | 2 → 2 |
| 3FQT/3FQU | pre | 0.755 | 0.118 → 0.131 | 0.757 → 0.798 | 3 → 3 |

### What the failing pairs rule out

- **7CIQ/7DYN, post-cutoff.** The repaired ensemble moved 0.218 Å for a 2.314 Å crystal change. Its signed projection onto the experimental change was −2.5% across all draws. Four 7CIQ samples and zero 7DYN samples passed the bond screen. The closest 7DYN prediction was only 0.460 Å from its own reference, despite failing chemistry. Even allowing all 100 combinations, including invalid ones, the smallest displacement error was 1.404 Å.
- **7CIQ/7CIR, post-cutoff.** One 7CIR draw passed, at a different index from all four passing 7CIQ draws. Considering all four valid cross-combinations, even the largest signed projection was −9.4% and the smallest error was 2.071 Å. A retrospective selection from those draws cannot give the correct direction. This says nothing about unsampled poses. The two post-cutoff contrasts share one sequence family.
- **4NNY/4NNX and 4NO0/4NO2, pre-cutoff.** With only two passing pairs each, the signed fractions were 51.5% → 51.6% and 6.1% → 6.8%. No inference about generalization follows from these small subsets.
- **Low-motion controls.** On the same passing indices before and after, mean displacement magnitude increased from 0.276 to 0.313 Å for 7RZD/7RZJ (post, five pairs), 0.113 to 0.125 Å for 7S7E/7S7F (post, four), and 0.234 to 0.240 Å for 3FQW/3FQX (pre, four). Filtering different draws did not explain the increase.

The alignment-independent check compared changes in peptide-to-groove Cα distances. Its error increased from 1.177 to 1.181 Å and 1.333 to 1.343 Å for the two post-cutoff large shifts, respectively 7CIQ/7CIR and 7CIQ/7DYN. Neither result depends on the choice of rigid coordinate frame. A paired resampling analysis over ten draws describes sampling variation at these inputs only. It does not estimate uncertainty across new families.

### Independent short run

A separate CPU check on the Mac used only query sequences, zero recycles, 50 diffusion steps and two draws per record for 7CIQ, 7DYN, 7RZD and 7RZJ. Identical inputs reused their original predictions. Only 3/8 passed the bond screen in either condition and none passed the expanded screen. No 7DYN draw passed. The control shift increased from 0.504 to 0.635 Å. This was a reduced-settings smoke test and is excluded from the LS6 totals.

### Interpretation

The data conversion destroyed bond information and must be fixed independently of model performance. The repaired predictions show that this defect alone cannot account for the missed rearrangements. A high-quality backbone fit to one state can coexist with wrong chemistry and a wrong state difference. On this benchmark, increased validity counts do not establish recovered motion. The available evidence does not distinguish a training limitation from limitations of representation or sampling.

## Input integrity and provenance

13 December 2026 · Source checkout c9ab882 · Upstream v1.0.0 at 34cf560 · Static dataset audit and validation on existing structures

## Why the old numbers need a qualifier

The old 21-record benchmark compared nine unchanged inputs with twelve inputs carrying incorrect token bonds. All eleven phosphorylated records had lost real peptide links. In the twelfth, 7S7E, a connection involving excluded atoms created an unrelated self-loop. These results characterize that preprocessing path. They cannot isolate an intrinsic inability of pretrained Boltz-1 to respond to chemical state.

### Evidence from the archive

[Boltz training data](https://github.com/jwohlwend/boltz/blob/main/docs/training.md) are distributed as tar files. I used byte ranges on the public RCSB target archive, ETag `41104b342e9852bd77c7f8a5698ca7d7-7743`. Its sampled entries declare atom fields first. In the affected rows, however, the numbers are chain, chain, residue, residue, atom, atom. On 7CIR the first tuple is `(2, 2, 378, 379, 3111, 3120)`. The old writer copied it by field name and produced `(3111, 3120, 378, 379, 2, 2)` with a chain-first header. Both ends then pointed at atom 2.

The [v1 writer](https://github.com/jwohlwend/boltz/blob/34cf5600e53f6b641e61291a31e8f5e11e3efd06/scripts/process/mmcif.py#L1072-L1096) and [v1 training loader](https://github.com/jwohlwend/boltz/blob/34cf5600e53f6b641e61291a31e8f5e11e3efd06/src/boltz/data/module/training.py#L103-L112) agree on chain-first positions. In the audited archive cases the loader’s positional cast of the original connection array would preserve the correct values. The project’s old by-name migration exposed the inconsistency. The evidence does not establish that pretraining, other datasets or the separate prediction parser have this defect.

| Raw member | First data byte | Bytes | Old writer reproduces cluster connections | New writer matches direct v1 cast |
|---|---:|---:|---|---|
| 4NO2 | 28,542,516,736 | 79,535 | Yes | Yes |
| 7CIR | 29,303,092,736 | 86,162 | Yes | Yes |
| 7DYN | 53,445,378,048 | 86,548 | Yes | Yes |

An independent contiguous 4 MiB prefix yielded 18 complete structures. Five had nonempty connection tables. Only one of 20 endpoints passed a by-name interpretation, while all 20 passed after repair. These are source checks, not a prevalence estimate for the full archive.

### Connection repair

The new writer checks one orientation across all rows of a structure, including masked chains. It requires nonnegative integral indices, chain and residue membership, atom membership within the residue, and bounds against the atom table. It accepts an unchanged orientation if valid, including empty tables or identical alternatives. If exactly one distinct orientation fits, it writes v1 values in v1 order. Invalid, mixed and genuinely ambiguous tables fail with the record ID. The procedure never reads a reference pose to choose a mapping. The separate migration script preserves all original inputs, copies unchanged files byte for byte, and records SHA-256 digests.

| Original split | Structures | Repaired tables | Bond matrices changed | Edges added | Edges removed |
|---|---:|---:|---:|---:|---:|
| Training | 914 | 90 | 87 | 130 | 125 |
| Validation | 99 | 22 | 20 | 28 | 24 |
| Test | 71 | 4 | 2 | 2 | 3 |
| Total | 1,084 | 116 | 109 | 160 | 152 |
| 21-record benchmark, overlapping the rows above | 21 | 12 | 12 | 24 | 12 |

Each undirected edge or self-loop counts once. Of 353 rows across all files, 173 survived the chain mask. All 706 endpoints failed ownership before the repair and passed afterward. The seven repaired files with unchanged matrices contained only masked links and produced no erroneous visible edges. No held-out predictions were generated for the 71-record split as part of this audit.

I ran the actual v1 loader with empty MSA metadata for this token test, the tokenizer, token featurizer and invalid-chain removal on both versions of all 1,084 structures. All token arrays, non-bond token features, masks, coordinates and other NPZ arrays were identical. The old removal path raised 109 key errors. The corrected path raised none. The previous load/tokenize/crop check passed all files even before repair. The new V13 check went from 968/1,084 to 1,084/1,084. A second migration audit requested zero changes. MSAs were absent from the Mac snapshot, so V12 could only be verified separately on LS6, where all 1,457 referenced files were present.

In the benchmark the 31 stored rows included three masked rows and four duplicates from alternate locations in 3FQU and 3FQX. The 24 distinct retained links match deposited mmCIF _struct_conn identities, with maximum absolute distance discrepancy below 0.0005 Å at the precision of the deposit. The original Mac subset independently yielded 20 matching links across eight records. Those subsets overlap. The [tokenizer](https://github.com/jwohlwend/boltz/blob/34cf5600e53f6b641e61291a31e8f5e11e3efd06/src/boltz/data/tokenize/boltz.py#L172-L183) feeds the [binary bond matrix](https://github.com/jwohlwend/boltz/blob/34cf5600e53f6b641e61291a31e8f5e11e3efd06/src/boltz/data/feature/featurizer.py#L534-L549) into the [initial pair embedding](https://github.com/jwohlwend/boltz/blob/34cf5600e53f6b641e61291a31e8f5e11e3efd06/src/boltz/model/model.py#L281-L286). The checkpoint’s 128 bond coefficients were all nonzero.

### Job provenance

LS6 job 3674992 logged the phosbench21 configuration, pretrained checkpoint and 21 validation records. Its log has twelve invalid-chain errors. Replaying the current input files reproduced exactly those twelve IDs and failing indices. The cluster files predate the run, the current configuration routes to data/processed, and all 53 Mac NPZ hashes matched LS6. Job 3675718 reproduced all 21 previous prediction arrays bit for bit with keyed noise off and both keyed repeats agreed on every array. Those facts strongly implicate the historical inputs. The old job did not log per-file hashes, so historical byte identity cannot be proven from the log alone.

### Controls and external evidence

- The two post-cutoff large changes [7CIQ](https://www.rcsb.org/structure/7CIQ) to [7CIR](https://www.rcsb.org/structure/7CIR) and [7DYN](https://www.rcsb.org/structure/7DYN) sample one family. Two contrasts do not constitute two independent successes.
- The [isomorphous MLL and DOT1L structures](https://doi.org/10.1038/s41467-023-39425-1) provide low-motion controls, alongside 3FQW/3FQX. Interpret 7S8F/7S8A separately because of glycerol and crystal form. Two additional MLL comparisons in the old 15-row table are same-state repeats. Removing only those changes 12 of 15 labeled indistinguishable to 10 of 13, with only 3 of 13 satisfying the literal between ≤ within criterion. Those labels are heuristic.
- The [HLA-A2 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC5589570/) supports large shifts for PKD2 and RQA_V and little backbone change for RQI. The 4NO5/4NO3 RQI pair has an extra N-terminal isoleucine in the second β2-microglobulin sequence. The heavy-chain termini differ too. This explains the poor index coupling, so it is descriptive only. In 4NO0/4NO2 the first heavy chain has two extra terminal residues and the first deposit includes another protein excluded by masking. In [5IEK](https://files.rcsb.org/download/5IEK.cif) versus [5IEH](https://files.rcsb.org/download/5IEH.cif), the deposited heavy-chain sequence has ARG versus ALA at label 45, author 44. The six-atom difference is more than a resolution issue.
- The [Boltz-1 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11601547/) specifies a 2021-09-30 cutoff. Twelve records precede it and nine follow. Dates establish eligibility, not guaranteed exposure. The [MHC-Fine](https://doi.org/10.1016/j.bpj.2024.05.011) accuracy benchmark uses different data and does not establish success on these matched changes.
- A [large comparative analysis](https://doi.org/10.1038/s41467-025-64116-4) finds many phosphorylation-associated differences are small. A [separate AF3 study](https://pubmed.ncbi.nlm.nih.gov/41432299/) also reports difficulty capturing state variability. These studies motivate the controls and separate assessment of accuracy versus motion. Neither attributes the current failures to this conversion bug.

### Reproducibility

Run from the repository root. The output path must be new. A 53-file Mac snapshot cannot supply the entire 21-record benchmark, so the full split check is for a complete input directory.

```sh
python -m pytest -q -p no:cacheprovider tests/test_connections.py
python scripts/audit_connections.py data/processed --require-ids data/processed/phosbench21_only.txt --output runs/checked_inputs
python scripts/audit_connections.py runs/checked_inputs
```

The checker alone returns exit status 1 when normalization is required. The writer, validator, migration command and 24 new tests are included in the patch. The three existing script-style tests passed when run separately, with fork for the atomic-dump test on macOS. Collecting the entire directory using pytest exits during collection because the pre-existing RMSD script calls sys.exit at import time.
