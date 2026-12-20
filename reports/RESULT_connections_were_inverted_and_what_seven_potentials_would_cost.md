# The connection fields were inverted, so the potentials would have protected the wrong atoms

2026-12-19. Answers the gating check: *does `connected_atom_index` actually include the
peptide bonds adjacent to modified residues?* **As stored, no. After normalisation, yes, and
nothing else.**

## 1. The gating check

`process_chain_feature_constraints` reads connections **by name**:
`connected_chain_index <- (chain_1, chain_2)`, `connected_atom_index <- (atom_1, atom_2)`.
Upstream's own meaning is fixed by `types.py:267` (`if atom_1 in atom_map`, where `atom_map`
is keyed by absolute atom index): `atom_1` is an absolute atom index, `chain_1` a chain index.

7CIR as stored:

```
{'chain_1': 3111, 'chain_2': 3120, 'res_1': 378, 'res_2': 379, 'atom_1': 2, 'atom_2': 2}
{'chain_1': 3124, 'chain_2': 3130, 'res_1': 379, 'res_2': 380, 'atom_1': 2, 'atom_2': 2}
```

3111 and 3124 are absolute **atom** indices sitting in the **chain** fields, and the atom
fields hold within-residue offsets. Read as stored, 7CIR's `connected_atom_index` is
`[[2,2],[2,2]]` — a self-pair on a heavy-chain atom — and `connected_chain_index` is
`[[3111,3124],[3120,3130]]`, indexing a 3-chain array with values above three thousand.

**Scale of it, measured over the whole processed set** (`/tmp/conncheck.py`, validity test
taken from `src/step6_write.py:reorder_connections`):

```
processed structures scanned      : 1084
  with at least one connection    : 116
  valid AS STORED                 : 0
  valid ONLY IF SWAPPED           : 116
  ambiguous (valid either way)    : 0
  valid neither way               : 0
```

**116 of 116.** Not a subset, not ambiguous. `step6_write.py` contains
`reorder_connections` precisely for this drift — its docstring says "Older processed files
copied those values by name, so even a v1 dtype can carry inverted IDs" — but the structures
on disk evidently never went through it.

## 2. What those connections are, which is why this matters

A pMHC-I complex stores a connection only for a bond standard polymer connectivity does not
infer. Here that means **exactly the peptide bonds flanking a modified residue**. After
normalisation:

```
7cir  2 connections   chain 2 res 378 PHE:C -- chain 2 res 379 SEP:N
                      chain 2 res 379 SEP:C -- chain 2 res 380 ARG:N
7dyn  4 connections   PHE378:C--SEP379:N, SEP379:C--ARG380:N,
                      ARG380:C--SEP381:N, SEP381:C--PRO382:N
7ciq  0 connections   (no modified residue)
4nny  0 connections
```

So `ConnectionsPotential` restrains **precisely our failure mode** — the covalent geometry at
the modified residue, which is what the covalent gate measures and where ~68% of modified
samples break. Read as stored it would have restrained a heavy-chain atom to itself and left
those bonds unprotected, while `VDWOverlapPotential` would have faulted on the chain index.
**Fixing `symmetric_chain_index` alone would not have been enough**: it would have moved the
failure from a crash to a wrong restraint.

## 3. An asymmetry the paired design has to account for

Across the benchmark, connections track the modification:

| pair | unmodified | modified |
|---|---:|---:|
| 7CIQ / 7CIR / 7CIS / 7DYN | 0 | 2 / 4 / 4 |
| 4NNY / 4NNX | 0 | 2 |
| 3FQT / 3FQU | 0 | 4 |
| 7RZD / 7RZJ | 0 | 3 |
| 7S8F / 7S8A | 0 | 2 |
| 3FQW / 3FQX | 0 | 4 |
| 5IEK / 5IEH | 0 | 2 |
| 4NO5 / 4NO3, 4NO0 / 4NO2 | 0 | 2 / 2 |

**Every unmodified member has zero.** So `ConnectionsPotential` acts on one arm of every
paired comparison and not the other. Turning it on is therefore *not* a neutral addition to a
paired experiment: a validity gain on the modified member cannot be separated from a restraint
the control never received. Any paired pilot must compare **potentials on vs off within the
same record**, not across the pair, or state the asymmetry explicitly.

## 4. The fix, and the eleventh patch state

Three changes, all in vendored code, declared as
`patches/boltz-src-with-potfix.expected.diff` (1739 lines) with a hard refusal to overwrite
any existing expected diff:

1. **`featurizer.py` emits the chain constraint features on the training/validation path**
   when `BOLTZ_EVAL_POTENTIALS=1`, by upstream's own logic rather than stubbed to an empty
   tensor. Stubbing would be right for pMHC-I and silently wrong for any record that does
   have symmetric chains. Verified: 7CIR's three chains carry entity_ids 0/1/2, so
   `symmetric_chain_index` is genuinely empty and `SymmetricChainCOMPotential` stays a no-op —
   the crash was a missing key for a term that computes nothing, exactly as
   `RESULT_eval_cannot_steer.md` predicted.
2. **`featurizer.py` normalises the connection field convention at read time**, refusing
   rather than guessing: it raises if both interpretations are valid, and raises if neither
   is. Read-time rather than regenerating `data/processed/structures/` because 900+ training
   records and every run to date depend on those files, and the potentials path has never run,
   so a read-time fix cannot change a single existing number.
3. **`diffusion.py` prints each potential's gradient norm once per `sample()`**, so which
   potentials are live is measured, not assumed.

Everything is gated on `BOLTZ_EVAL_POTENTIALS` except the normalisation, which sits inside
`process_chain_feature_constraints` and is unreachable unless that flag or
`compute_constraint_features` is set.

## 5. All seven potentials, and whether the divergent pipeline is necessary

**The native path already does all of it, with no code change.** `boltz predict`:

- computes residue constraints at parse time and dumps them to
  `processed/constraints/<id>.npz` (`main.py:492-494`),
- wires `constraints_dir` into `BoltzInferenceDataModule` (`main.py:743-754`), which loads
  them (`inference.py:69-72`) and passes `compute_constraint_features=True`
  (`inference.py:202`),
- and already carries **`--sampler_preset hydra`**, a local patch matching all five divergent
  sampler parameters (`rho=7, gamma_0=0.8, gamma_min=1.0, noise_scale=1.0, step_scale=1.0`),
  added because "step_scale alone is not enough — that partial match is precisely the trap,
  because it looks like a fix".

By contrast, getting all seven onto the hydra path needs **two** further vendored changes plus
a data-generation step: `training.py` has **no constraints plumbing at all** (grep returns
nothing), and `<id>.npz` residue constraints would have to be generated for 1084 records
through `schema.py`'s RDKit routines.

So, directly to the question *are we unnecessarily maintaining a divergent evaluation
pipeline?* — **partly, and less than it looks.** The hydra path is necessary for training and
fine-tuning, and for matched-depth validation inside a training run; that is not duplication.
For sampling-only evaluation it is now largely redundant, because the sampler preset already
matches and because **every local patch lives in `diffusion.py`'s `sample()`, which both paths
call** — keyed noise, basin init, contrast guidance, bond projection and the AF3-ReD repulsion
all work on the predict path unchanged.

**Recommendation.** Do not plumb residue constraints into the hydra path. Use
`boltz predict --sampler_preset hydra --checkpoint <ours>` for the all-seven-potentials
question, and keep hydra for training, fine-tuning and matched-depth validation. The two
changes above are still worth keeping: they unblock the two potentials that bear on our
validity question on the path where all our baselines already live, which is what makes a
within-record paired comparison possible at all.

---

## 6. Numerical equivalence with potentials disabled: exact

Job 3696852, `mhc1_eval_cirdyn_s50.yaml` (potentials off), `BOLTZ_SEED=20261216`,
`BOLTZ_EVAL_POTENTIALS` unset, against the stored pre-patch block
`capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216`:

```
7cir   pre (50, 3184, 3)   post (50, 3184, 3)   max |delta| 0.000e+00 A   50/50 bitwise identical
7dyn   pre (50, 3188, 3)   post (50, 3188, 3)   max |delta| 0.000e+00 A   50/50 bitwise identical
```

Not "within tolerance" — **exactly zero across all 100 samples and 318,600 atoms**. The
eleventh patch state is inert with the flag unset, demonstrated rather than argued, so every
number produced to date stands unchanged.

Repeated on the **twelfth** state (`potfix2`, job 3696890), which adds the residue-constraint
key emission, since the proof must attest to the tree that will actually run:

```
7cir   max |delta| 0.000e+00 A   50/50 bitwise identical
7dyn   max |delta| 0.000e+00 A   50/50 bitwise identical
```

Both declared states are inert with `BOLTZ_EVAL_POTENTIALS` unset, each verified against the
same stored pre-patch block.

Incidentally this shows the sampler is **bitwise reproducible** under keyed noise when
guidance is off. That does not revive the withdrawn bit-identity claim for the AF3-ReD sanity
arm: that arm runs with `guidance_update: true`, where the potential gradients go through
`scatter_reduce(..., "sum")` and determinism is not guaranteed. The withdrawal was correctly
scoped.

## 7. The same inversion explains the missing dump metadata

The equivalence job logged:

```
[structure_dump] 7cir: remove_invalid_chains failed, coords.npz kept: KeyError: np.int32(3111)
[structure_dump] 7dyn: remove_invalid_chains failed, coords.npz kept: KeyError: np.int32(3111)
```

**3111 is the inverted `chain_1` value.** `types.py:269` does
`new_connection["chain_1"] = chain_map[chain_1]`, and 3111 is not a chain. So the reason
7CIR, 7CIS and 7DYN never get residue metadata in their dumps — which forced the
`data/processed/structures/<id>.npz` fallback in `src/afred_repulsion.py` — is this same
field inversion, **not** the explanation recorded in `structure_dump.py`'s comment ("a record
carrying a connection whose residue or chain was dropped"). That comment described the
mechanism correctly and attributed the cause wrongly.

One bug, three symptoms: the steering crash is a missing key for a no-op potential, the
missing dump metadata is a `KeyError` on an atom index used as a chain index, and the
connectivity restraint would have protected the wrong atoms. Normalising the stored data
would fix all three at the source; the read-time fix in the featurizer addresses only the
third, deliberately, because regenerating the structures would touch files every run to date
depends on.
