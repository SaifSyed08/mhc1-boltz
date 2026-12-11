# Parent typing changes what the peptide metric measures; no accuracy effect survives scope-matching

**Status:** negative result, plus a method note that matters more than the
result. The `off → treatment` contrast was **invalid on the metric first used**;
on every scope-matched metric there is no effect in either direction.
`treatment → sham` is valid and shows nothing above 0.02 Å.

**Runs:** 3667892 / 3667893 / 3667894, each COMPLETED in ~20 min, exit 0:0, same
node, same checkpoint (md5 `81c6339c7553bec981ca62c5e9e78db5`).

## RETRACTION

The first version of this file led with **"typing the residue makes the peptide
worse, median off−treatment −0.14 Å, negative on 4 of 7."** That is withdrawn.
An independent audit found the cause and I verified it directly.

`src/peptide_rmsd.py:192` selects each CA **through the frame index**, after
filtering on `frame_resolved_mask`. A non-standard residue has no resolved
frame, so in the `off` arm the modified residue's CA is **dropped from the
metric entirely**:

```
  metric       count key    off / treatment / sham, per phospho record
  pep_rmsd     n_pep_ca     9/10/10  7/9/9  8/10/10  8/9/9  8/9/9  8/9/9  8/9/9
  ca_rmsd      n_all_ca     385/386  383/385  383/385  383/384 ...
  pep_rmsd_all n_pep_ca_all 10/10/10 9/9/9  10/10/10 9/9/9  9/9/9  9/9/9  9/9/9
```

`off` was scored on **7–9** peptide CA where the typed arms were scored on
**9–10**, and the extra atoms are precisely the modified residues — the hardest
ones. 7CIS and 7DYN carry two SEP each and were therefore missing two atoms, not
one, which is the whole of the "the penalty scales with the number of retyped
residues" subgroup claim. It was the artifact, doubled.

**The repo already knew.** `src/peptide_rmsd.py`'s docstring names these exact
records: *"7dyn is scored on 8 of its 10 alpha carbons, 7cir on 9 of 10, 7cis on
7 of 9."* I scored the one contrast that invalidates on the one metric it
invalidates, and `scripts/mod_ca_audit.py` exists in this repo for precisely
this comparison.

`scripts/typing_accuracy_arms.py` now **refuses** to print a cross-arm
difference on a metric whose atom count differs between those arms. A
scope-mismatched comparison is not a weak result; it is a different
measurement, and a script that prints it anyway will be quoted.

## The three arms

| arm | dataset | SEP typed as |
|---|---|---|
| `off` | `data/processed` | per-atom, `res_type` UNK |
| `treatment` | `data/processed_typed_treatment` | SER, `is_standard` True |
| `sham` | `data/processed_typed_sham` | TRP, `is_standard` True |

Each arm needed its own config file.
`EVAL_EXTRA="data.datasets.0.target_dir=..."` cannot work:
`boltz-src/scripts/train/train.py:110` does a plain
`OmegaConf.merge(raw_config, args)` with no hydra override grammar, so the
dotlist key `datasets.0` is parsed as a DictConfig and the merge raises
`Cannot merge DictConfig with ListConfig`. Jobs 3667759–61 all died that way in
under four minutes.

**The arms are otherwise identical** and this was checked rather than assumed:
the three configs differ in exactly two lines (an `# ARM:` comment and
`target_dir`); `BOLTZ_SEED=42` in all three logs; same patch state
(`training-path + parent_typing`); the record → (rank, batch_idx) mapping is
identical for all 99 records; 3 samples per record everywhere.

## The null channel

**Bit-identical on all 92 non-phospho records, compared field by field over
every key of every row — 30 fields, including all per-sample lists, not only the
four RMSDs. 0 mismatches.** The run is deterministic, so any nonzero phospho
difference is caused by the retyping and by nothing else.

It is also not vacuous: md5 over all 1,084 npz shows **1,066 byte-identical
across the three datasets, 18 differing, and all three differing from each other
for each of those 18** — exactly the 7 validation plus 11 train phospho records.
`manifest.json` and all four id lists are md5-identical.

## The result

Exact two-sided sign test, n = 7. **Nothing short of 7-of-7 reaches p < 0.05**
at this n (4/7 → p = 1.0; 5/7 → 0.45; 6/7 → 0.125).

```
  pep_rmsd_all (scope-matched)
    off-trt   median  median +0.0349   treatment worse on 3/7  (p = 1.0000)
    off-trt   best    median -0.0073   treatment worse on 4/7  (p = 1.0000)
    trt-sham  median  median -0.0203   sham worse on 4/7       (p = 1.0000)
  groove_rmsd (scope-matched)
    off-trt   median  median -0.0005   treatment worse on 4/7  (p = 1.0000)
  ca_rmsd (SCOPE MISMATCHED, off-trt refused)
    trt-sham  median  median -0.0103   sham worse on 6/7       (p = 0.1250)
```

**1. No accuracy effect survives, in either direction.** On the scope-matched
peptide metric the median `off − treatment` is **+0.03 Å** (treatment nominally
*better*), 3 of 7, p = 1.0; best-of-3 gives −0.007 Å. The groove is flat to
0.0005 Å. The aggregation choice also mattered and the first version never said
so: even on the *unmatched* metric, best-of-3 gives +0.004 Å rather than
−0.14 Å, and `val/lddt` in this repo is explicitly a best-of-N metric
(`model.py:704`).

Per record, scope-matched:

```
    record       off     treat      sham     off-trt    trt-sham  n_SEP
    7cir      2.0624    2.4304    2.3778     -0.3680     +0.0526      1
    7cis      0.9395    0.8587    0.9653     +0.0808     -0.1066      2
    7dyn      0.8850    1.6329    1.7417     -0.7479     -0.1088      2
    7rzj      0.4976    0.4627    0.4953     +0.0349     -0.0326      1
    7s7f      0.4530    0.5206    0.5409     -0.0676     -0.0203      1
    7s8a      0.8730    0.7790    0.7664     +0.0940     +0.0126      1
    7s8e      0.8685    0.7370    0.7339     +0.1315     +0.0031      1
```

**7DYN is the only large residual, at −0.75 Å. n = 1.** 7CIS, its fellow
doubly-phosphorylated record, *reverses* to +0.08 Å once the scope is matched,
so there is no dose-response in the number of retyped residues. A provenance
confound also separates the records at least as well as SEP count does:
{7CIR, 7CIS, 7DYN} share heavy-chain MSA/template `4g8g_a` and 2020–21 deposit
dates, {7RZJ, 7S7F, 7S8A, 7S8E} use `7rzd_a`. Nothing here is attributable to
chemistry at n = 2 versus n = 5.

**2. The identity contrast is the only attributable comparison, and it is below
the detection floor.** `treatment → sham` is the one contrast that is
scope-matched by construction — both set `is_standard=True`, so counts, token
counts and frames are identical and only the residue's identity differs. It
favours `treatment` on 6 of 7 for `ca_rmsd` with median −0.010 Å, but
**p = 0.125**, and 0.010 Å on a 385-atom complex is one to two orders of
magnitude below the coordinate uncertainty of the crystal structures being used
as truth. On `pep_rmsd_all` it is 4 of 7, p = 1.0. **Read this as no detectable
difference with a consistent sign, not as a result.** The first version called
it "consistently in sign" and listed it as a finding; that was an overclaim
across 8 looks (4 metrics × 2 contrasts).

**3. `off → treatment` bundles four changes, not two.** Identity, tokenization
granularity, *the token's representative atom* (the non-standard branch of
`tokenize/boltz.py` sets `center_idx` per atom and ignores `atom_center`
entirely, so typing also moves it to CA and the distogram atom to CB), and the
frame mask. Even if an effect had survived, it could not have been attributed.
`treatment → sham` is unaffected by all four.

## What this does and does not say about the geometry result

The correct reconciliation is **not** the one the first version gave. It said
"the geometry gain on the predict path came from repairing the leaving-atom
defect; there is nothing here for it to repair." But
`RESULT_typing_four_arms.md` **withdrew** the leaving-atom findings, and its
surviving claim is `prune → treatment`: broken C–N 22/60 → 1/60 with the atom
set held fixed, i.e. the naming channel.

Since no SEP in the preprocessed data carries an OXT (verified: all 20 carry
exactly `N CA CB OG C O P O1P O2P O3P`), eval-path `off → treatment` **is**
predict-path `prune → treatment`. The two reports measure the same intervention
on two channels, which is a cleaner dissociation than the one I claimed:

> **Parent typing repairs the modified residue's local geometry (22/60 → 1/60
> broken peptide bonds) and has no measurable effect on where the peptide is
> placed (+0.03 Å, p = 1.0, n = 7).**

Note also that the first version's sentence "there is no OXT in the preprocessed
data" is false as written. Scanning all 1,084 records: **117 OXT atoms across 67
records**, on genuine C-termini and on `ACY` ligands. The load-bearing claim —
no *SEP* carries one — holds.

## Two defects in `retype_processed.py`, now fixed

- It printed **"records hard-linked unchanged : 1066"** by counting the branch
  it took, not whether `Path.hardlink_to` succeeded. On LS6's Lustre filesystem
  it always fails and falls through to `shutil.copy2`: every file has
  `st_nlink = 1` and a distinct inode, and each typed dataset is a full
  **104 MB** copy. So the docstring's "costs almost no disk and cannot drift
  from the source" was false in both halves, and this report repeated the
  number. The counter now reads `st_nlink`.
- `np.savez` dropped the source's compression, doubling every rewritten record
  (79,746 → 159,144 bytes). Now `savez_compressed`.

**The existing datasets were not rebuilt.** Their *content* is verified
byte-identical where it should be (md5 over all 1,084 files, and a read-back
check of all 18 rewritten records), so rebuilding would change nothing a result
depends on and would only put distance between the committed numbers and the
files that produced them.

## Known weakness, unchanged

`const.ref_atoms["SER"]` is `N CA C O CB OG` with `C` at index 2, while the
stored SEP order is `N CA CB OG C O ...` — so a typed residue's frame is
(N, CA, **CB**) rather than (N, CA, C). Position 1 is CA in both, so the CA
selection itself is correct and the mis-framing does not reach the model under
this config: `confidence_prediction: false` in all three configs, and both boltz
consumers of frames (`model/loss/confidence.py` and `model/loss/validation.py`'s
`compute_pae_mae`) are gated on it at `model.py:726`. The first version said
frames are consumed "only by confidence.py", which missed the second file and,
more importantly, missed that `src/peptide_rmsd.py` reads `frames_idx` and
`frame_resolved_mask` too — which is how the mask flip became the artifact above.

**If anyone turns confidence on, these datasets are not safe.** The residue's
atoms must be reordered first, with a full index remap of bonds, coords,
`atom_center` and `atom_disto`.

## Read the n

The **test split holds zero phosphorylated records**, so it cannot be used. 92
of the 99 validation records are controls. This is **7 paired records**, and at
n = 7 the sign test cannot resolve anything short of unanimity.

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
python3 -I scripts/typing_accuracy_arms.py     # prints the scope check first
python3 -I scripts/mod_ca_audit.py             # the pre-existing scope tool
```
