> # CORRECTED -- READ THIS FIRST
>
> **The OXT result is version-scoped, and the CA-C result is not yet
> attributable.** Verified directly against `jwohlwend/boltz` `main`:
> `src/boltz/data/parse/schema.py:852` passes `drop_leaving_atoms=True` for
> every non-standard residue, unconditionally, and line 721 drops any atom
> whose CCD `leaving_atom` flag is set. So current Boltz does NOT retain OXT.
> Upstream reported this as issue #94 on 2024-12-06 -- with a poly-Ala + SEP
> reproducer, i.e. our exact case -- and fixed it in PR #93 (merged
> 2025-05-09), generalised in PR #349 (2025-06-11).
>
> Every measurement below is on the vendored **Boltz-1 v1.0.0** checkout
> (commit `34cf560`). "120/120 internal OXT" is a true statement about
> v1.0.0 and a false statement about Boltz today. It must never be stated
> unqualified.
>
> This also puts the CA-C stretch in question. With OXT retained, the
> carbonyl carbon carries CA, O, OXT *and* the peptide N -- an
> over-coordinated carboxylate where a peptide carbonyl belongs -- so the
> stretched CA-C may be a downstream consequence of the leaving-atom bug
> rather than an independent defect. The two are not separable in the data
> below, because every arm that prunes OXT also retypes the residue.
>
> **The deciding experiment is a fourth arm: prune the leaving atoms and
> leave the residue typed UNK.** If the CA-C stretch disappears, the finding
> collapses into issue #94 and is 19 months old. If it survives, it is an
> independent and unreported defect. Do not present the CA-C result, to
> Ernest or upstream, until that arm has run.

# Backbone chemistry of phosphorylated residues, n=20 per arm

Reproduce with:

    python3 scripts/geometry_audit.py --chain C $(ls -d runs/chem_intervention_n20/pre/*)
    python3 scripts/geometry_audit.py --chain C $(ls -d runs/chem_intervention_n20/abrupt1/*)

Truth-free: reads output coordinates only. No deposit, no RMSD, no model
internals. Every number below is a statement about chemistry, not about
whether the prediction is correct.

## Design

One peptide scaffold. Positions 4 and 6 are substituted and nothing else
changes, so the arms differ only in the chemistry at those positions:

| arm | position 4 | position 6 | role |
|---|---|---|---|
| `none` | unsubstituted | unsubstituted | scaffold baseline |
| `ala4`, `ala4_ala6` | ALA | ALA | small neutral control |
| `asp4`, `asp4_asp6` | ASP | ASP | **charge control** |
| `glu4` | GLU | — | **charge control** |
| `sep4`, `sep4_sep6` | SEP | SEP | phosphoserine |
| `tpo4` | TPO | — | phosphothreonine |

Asp and Glu matter: they carry the phosphate's negative charge on a residue
Boltz types normally. If the pathology below were an electrostatic artefact,
they would show it. They do not.

Two checkpoints, 20 diffusion samples per arm per checkpoint: 360 structures,
120 phosphorylated and 240 unmodified.

Thresholds, stated in `scripts/geometry_audit.py` rather than imported, so the
counts do not depend on a library's idea of ideal geometry: peptide bond C(i)-N(i+1)
accepted in [1.20, 1.50] Å (ideal 1.329), CA-C in [1.40, 1.70] (ideal 1.525),
N-CA in [1.30, 1.60] (ideal 1.458), CA-CA(i+1) in [2.70, 4.10], heavy-atom
clash floor 2.20 Å.

## Result

Cells are "files with at least one violation / files in the arm".

### `pre` checkpoint

| arm | class | files | C-N | OXT | CA-CA | N-CA | CA-C | clash | gap |
|---|---|---|---|---|---|---|---|---|---|
| ala4 | standard | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ala4_ala6 | standard | 20 | 0 | 0 | 0 | 0 | 0 | 2/20 | 0 |
| asp4 | standard | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| asp4_asp6 | standard | 20 | 0 | 0 | 0 | 0 | 0 | 1/20 | 0 |
| glu4 | standard | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| none | standard | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| **sep4** | phospho | 20 | 13/20 | **20/20** | 1/20 | 0 | **20/20** | 0 | 0 |
| **sep4_sep6** | phospho | 20 | 17/20 | **20/20** | 0 | 0 | **19/20** | 0 | 0 |
| **tpo4** | phospho | 20 | 11/20 | **20/20** | 0 | 0 | **20/20** | 2/20 | 0 |

### `abrupt1` checkpoint (fine-tuned)

| arm | class | files | C-N | OXT | CA-CA | N-CA | CA-C | clash | gap |
|---|---|---|---|---|---|---|---|---|---|
| ala4 | standard | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| ala4_ala6 | standard | 20 | 0 | 0 | 0 | 0 | 0 | 1/20 | 0 |
| asp4 | standard | 20 | 0 | 0 | 1/20 | 0 | 0 | 0 | 0 |
| asp4_asp6 | standard | 20 | 4/20 | 0 | 0 | 0 | 0 | 3/20 | 0 |
| glu4 | standard | 20 | 3/20 | 0 | 0 | 0 | 0 | 6/20 | 0 |
| none | standard | 20 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| **sep4** | phospho | 20 | 3/20 | **20/20** | 0 | 0 | **20/20** | 0 | 0 |
| **sep4_sep6** | phospho | 20 | 19/20 | **20/20** | 0 | 0 | **19/20** | 0 | 0 |
| **tpo4** | phospho | 20 | 16/20 | **20/20** | 0 | 0 | **13/20** | 0 | 0 |

## What survives, in order of strength

**1. Internal OXT: 60/60 phosphorylated vs 0/120 unmodified, on both
checkpoints.** 120/120 vs 0/240 pooled. OXT is the terminal carboxyl oxygen of
a free amino acid; on an internal residue it is chemically impossible. It
appears on every phosphorylated residue in every sample and on no unmodified
residue in any sample. This is the most categorical number in the project.

**2. CA-C of the modified residue is stretched, and only that residue's.**
111/120 phosphorylated samples vs **0/240** unmodified. The violation is
localised with no spillover at all -- it is always the SEP or TPO's own CA-C,
never a neighbour's:

| checkpoint | arm | residue | samples | mean CA-C (Å) |
|---|---|---|---|---|
| pre | sep4 | SEP4 | 20/20 | 1.957 |
| pre | sep4_sep6 | SEP4 | 14/20 | 1.787 |
| pre | sep4_sep6 | SEP6 | 19/20 | 1.810 |
| pre | tpo4 | TPO4 | 20/20 | 1.925 |
| abrupt1 | sep4 | SEP4 | 20/20 | 1.838 |
| abrupt1 | sep4_sep6 | SEP4 | 15/20 | 1.737 |
| abrupt1 | sep4_sep6 | SEP6 | 18/20 | 1.815 |
| abrupt1 | tpo4 | TPO4 | 13/20 | 1.800 |

Against an ideal of 1.525 A, 1.74-1.96 A is a 14-28% stretch. No unmodified
residue anywhere in 240 samples leaves the accepted range.

The 1.70 A bound is conservative, not load-bearing. Full distributions:
unmodified CA-C n=3440, min 1.482, **max 1.554**, mean 1.520; phospho n=160,
mean 1.817, max 2.058. The control stays at **0/240 for every bound from 1.60
to 2.00 A**, and at a 1.60 A bound the phospho count is **119/120**. A
stricter threshold gives a stronger result.

**Corrected mechanism** (the earlier "one defect reported twice" claim was
chemically wrong and is withdrawn; found by independent audit). A free amino
acid's CA-C is ~1.52 A. A carboxylate terminus does not lengthen CA-C, and no
reference conformer anywhere has a CA-C of 1.74-2.06 A, so the length is not
inherited from the CCD entry. A pasted rigid conformer would also give a
near-constant bond; it does not:

| arm | SEP4 CA-C mean | SD | neighbouring PHE3 CA-C SD |
|---|---|---|---|
| pre/sep4 | 1.957 | **0.0411** | 0.0026 |
| abrupt1/sep4 | 1.838 | **0.0262** | 0.0038 |

SEP4's CA-C varies 10-16x more than a neighbouring standard residue's,
spanning 1.843-2.036 within a single arm, and its C-O ranges 0.795-1.602 A
across samples. The two measures also dissociate: OXT is 120/120 while CA-C is
111/120, so nine samples carry the spurious atom with an acceptable bond.

So they are **two measurements, not one**. The OXT is a *topology* defect --
the atom set comes from the free-monomer CCD entry and the leaving atoms are
never pruned -- and it is deterministic. The CA-C stretch is a *coordinate
prediction* defect in the diffusion output: present in most but not all
samples and varying continuously. They share a root cause, because C carrying
CA, O, OXT **and** the peptide N is an over-coordinated carboxylate where a
peptide carbonyl belongs, and the sampler responds to that variably.

These structures were generated with `--no_potentials`, so no bond-idealising
steering was active in any arm. That strengthens the control rather than
weakening it: with nothing enforcing geometry, standard residues still land at
1.520 +/- 0.009 A.

**3. The charge controls are clean.** Asp and Glu carry the phosphate's charge
and show zero OXT and zero CA-C violations on both checkpoints. The pathology
tracks *how the residue is represented*, not what charge it carries.

## What does NOT survive, and must not be claimed

**Clashes say nothing.** Phosphorylated 3.3% / 0.0% against unmodified 2.5% /
8.3%. On the fine-tuned checkpoint the unmodified arms clash *more*. Any
earlier statement that the phospho arms clash worse is withdrawn. The worst
clash in the phospho arms (1.83 Å) is not worse than the unmodified arms'
(1.45-2.12 Å).

**CA-CA says nothing.** 1/60 and 0/60 against 0/120 and 1/120.

**"0 out-of-range peptide bonds in unmodified predictions" holds only on the
`pre` checkpoint.** On `abrupt1`, `asp4_asp6` and `glu4` give 7/120. Quote the
C-N comparison as **63-68% phosphorylated vs 0-6% unmodified**, not as
"68% vs zero". The 68.3% figure itself is exact and reproduces, but its control
is 0% on one checkpoint and 5.8% on the other.

Prefer the OXT and CA-C numbers to the C-N number in any case. They are
checkpoint-independent, localised to the modified residue, and 0/240 in the
controls.

## Why this was not committed before

**Corrected, after audit: the earlier account of this was wrong.** It claimed
the script could not run against this dataset because it read PDB only while
the dumps are mmCIF. These 360 structures *are* PDB files, in `predictions/`
directories, with the peptide in chain `C` -- `ls6_chem_intervention.slurm`
passes `--output_format pdb` deliberately, and the reproduce command above
passes `--chain C`. The pre-fix script discovered `*.pdb` under `predictions`,
defaulted `--chain` to `C`, and used `read_pdb`. **It would have run on this
data.**

What actually blocked the table was the column-label bug below, and
arm-level classification. The mmCIF reader and the shortest-chain heuristic
were added for the `structure_dump` outputs, which are a different dataset;
with respect to every number in this report they are **unexercised code
paths**, and the audit found four live bugs in them (quoted-value tokenizing,
missing model filter, a `label_seq_id == '.'` fallback that fabricates one
pseudo-residue per atom, and chain ids not stripped of quotes). None of those
touch this table. They must be fixed before the reader is pointed at real
mmCIF.

Per-file classification is likewise needed for the 21-record eval arms, which
mix phosphorylated and unmodified peptides. For `chem_intervention_n20` each
arm holds exactly one peptide sequence across its 20 samples, so per-file and
arm-level labelling are equivalent. **The control in this report is therefore
a cross-arm comparison** -- `sep4`/`tpo4` against `ala4`/`asp4`/`glu4`/`none`
-- at fixed checkpoint, scaffold and sampling, with only positions 4 and 6
differing. That is still a good control; it is just not the within-arm one
previously described.

Two bugs the first run of the fixed script exposed, both now fixed:

* Consecutive entries in the residue list were assumed bonded. `7sih`'s
  deposited peptide is missing residue 6, so 5->7 was measured as a 3.84 Å
  "peptide bond" -- putting a violation on the crystal, which is the floor the
  thresholds are calibrated against. Adjacency now requires consecutive
  numbering, and gaps are reported as `gap`.
* The table's column header derived labels from `key.split("_")[0]`, which
  rendered `CA_CA` and `CA_C` both as "CA" and `N_CA` as "N". The 20/20 column
  was consequently read as N-CA when it is CA-C. Columns now carry
  unambiguous names.
