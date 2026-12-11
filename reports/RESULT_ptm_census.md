# How many modifications can the model name? A census of the CCD

Reproduce with:

    curl -sSL -o components.cif.gz \
      https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz
    python3 -I scripts/ptm_census.py components.cif.gz \
      --boltz-const boltz-src/src/boltz/data/const.py --label boltz-1
    python3 -I scripts/ptm_census.py components.cif.gz \
      --boltz-const <boltz main>/src/boltz/data/const.py --label boltz-2

Runs in 14 s on a login node. No GPU, no predictions, no ground truth: this is
a statement about the model's vocabulary and the PDB's dictionary, nothing else.

## Why this exists

Every chemical result in this project so far is **one peptide scaffold with two
substituted positions**. That is a case report, and the obvious objection to it
is that phosphoserine might be a special case. But the mechanism proposed —
a modified residue reaches the network as atoms and not as an identity, because
the residue alphabet has no entry for it — is not specific to phosphate or to
MHC. If it is right, it applies to every modified residue in the PDB, and the
size of that set is a fact about the field rather than about one experiment.

So: count.

## Result

Of **52,351** components in the Chemical Component Dictionary, **1,837** are
peptide-linking residues and **1,817** of those are non-standard — a
post-translational modification or a residue variant.

| | count | |
|---|---:|---|
| non-standard peptide-linking residues in the CCD | **1,817** | |
| absent from the residue alphabet (`const.tokens`) | **1,816** | **99.9%** |
| with no curated atom set (`const.ref_atoms`) | **1,816** | 99.9% |
| no curated atom set **and** CCD template carries leaving atoms | **1,603** | 88% |
| declaring a standard parent residue in the CCD | **1,130** | 62% |
| unnamed **and** inheriting leaving atoms **and** with a declared parent | **1,007** | 55% |

The single non-standard code present in the alphabet is `UNK`.

**Boltz-1 v1.0.0 and Boltz-2 (`main`) produce identical numbers**: 33 alphabet
entries, 32 curated atom sets, 1,816 of 1,817 unnamed. Boltz-2's modified
residue change — its tokenizer carries the comment `# Modified residues in
Boltz-2 are tokenized at residue level` — altered the tokenization granularity
and left the vocabulary untouched. The fix and the deficit are in different
channels.

Boltz-2's protein alphabet, verified directly in `const.py`, is
`canonical_tokens` = the twenty standard residues plus `UNK`. There is no
`SEP`, `TPO` or `PTR` entry in either release.

## The three measured residues

| code | parent declared | name | in alphabet | curated atoms |
|---|---|---|---|---|
| `SEP` | `SER` | PHOSPHOSERINE | no | no |
| `TPO` | `THR` | PHOSPHOTHREONINE | no | no |
| `PTR` | `TYR` | O-PHOSPHOTYROSINE | no | no |

The parent column is the PDB's own `_chem_comp.mon_nstd_parent_comp_id`. It is
declared for 1,130 of the 1,817, which is why a fix needs no curated mapping of
ours: the dictionary already carries the answer for the majority of cases, and
falls back cleanly to the unknown token for the rest.

## One thing this does NOT show

**Every** free amino acid monomer in the CCD carries `OXT`/`HXT`, the standard
twenty included — `SER`, `THR` and `TYR` all do. That is a property of the
dictionary, which describes free monomers, not evidence about any model.

Standard residues escape the consequence only because `const.ref_atoms`
curates an atom set for them that excludes the terminus. So the figure that
carries meaning is not "1,604 components carry leaving atoms" but the
conjunction: **1,603 non-standard peptide-linking residues have no curated
atom set and a template that carries leaving atoms**, and therefore inherit a
free amino acid's terminus with nothing to override it.

This also means the census does not prove that all 1,603 are mispredicted. It
proves they are *unnamed and uncurated*. The measured consequence — a spurious
internal `OXT` in 120/120 samples and a CA–C bond stretched to 1.74–1.96 Å
against an ideal of 1.525 in 111/120, against 0/240 in unmodified controls — is
established for `SEP` and `TPO` only, on one scaffold
([`RESULT_geometry_n20.md`](RESULT_geometry_n20.md)). The census establishes
scope for the *representation* claim, not for the geometry measurement.

## What it is good for

It converts "Boltz mishandles phosphoserine in an MHC groove" into a statement
with a denominator: **of the 1,817 modified residues the PDB defines, current
Boltz releases can name one, and 1,007 of them are simultaneously unnamed,
inheriting a free monomer's terminus, and carrying a parent residue the model
could have used instead.**

Families affected, all unnamed in both releases and all carrying leaving atoms
in their CCD template: phosphorylation (`SEP`, `TPO`, `PTR`, `PHD`, `NEP`),
acetylation (`ALY`, `MLY`, `M3L`), methylation (`MLZ`, `M3L`, `AGM`, `MEN`),
hydroxylation (`HYP`, `HY3`), oxidation and nitration (`NIY`, `CSO`, `CSD`,
`OCS`, `CSX`), citrullination (`CIR`), carboxylation (`CGU`). These are not
obscure: hydroxyproline is collagen, citrulline is the autoantigen in
rheumatoid arthritis, `CGU` is the vitamin-K-dependent clotting modification.

## Next

The census says nothing about whether other models share the gap. The same
script takes any `const.py`-style alphabet; the comparison worth running is
against Chai-1, which pruned leaving atoms in
[PR #62](https://github.com/chaidiscovery/chai-lab/pull/62) (merged
2024-09-18) and therefore separates the atom-set defect from the naming defect.
If Chai names no more residues than Boltz while having correct atom sets, the
two channels are cleanly separated and the naming channel is isolated.
