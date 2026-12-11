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

# Upstream proposal: stop discarding the identity of modified residues

Target: [jwohlwend/boltz](https://github.com/jwohlwend/boltz), `main` (Boltz-2).
Status: drafted, not filed. Nothing here has been sent upstream.

## The claim in one paragraph

Boltz-2 assigns every modified residue the **unknown** token, so phosphoserine
is represented to the trunk as "some residue" carrying phosphate atoms. The
information needed to do better is already in the PDB's Chemical Component
Dictionary, which Boltz already downloads and reads, and is thrown away in a
single line at cache-build time. Boltz-2 also *already* marks these tokens
`modified=True`, so the indicator channel is present. What is missing is only
the identity. Supplying it is a small, local change that uses the PDB's own
declared parent rather than any hand-written mapping.

## The three discards

Each is one line, and they compound.

**1. The CCD cache drops the parent residue.** `scripts/process/ccd.py`:

```python
components = ccd_reader.read_pdb_components_file(components)
mols = []
for name, component in components.items():
    mol = component.component.mol
    mol.SetProp("PDB_NAME", name)
    mols.append(mol)
```

Only the RDKit molecule and the component's name survive. The CCD record for
`SEP` declares:

```
_chem_comp.mon_nstd_parent_comp_id                SER
_chem_comp.type                                  "L-PEPTIDE LINKING"
_chem_comp.name                                  PHOSPHOSERINE
```

(verified against <https://files.rcsb.org/ligands/view/SEP.cif>). Both the
declared parent and the linking type are discarded. Confirmed on the cached
artefact: `ccd.pkl["SEP"].GetPropsAsDict()` has exactly one key, `PDB_NAME`.

So the parent is authoritative, maintained by the PDB, and covers every
modified residue in the dictionary — not just the three phospho residues. No
curated dictionary is needed or wanted.

*Unverified:* whether `pdbeccdutils`' `Component` surfaces
`mon_nstd_parent_comp_id` directly or whether it must be read from the raw CIF
dictionary. `pdbeccdutils` is not installed in our environment, so this was not
checked. It is an implementation detail; the field is certainly in the file
`read_pdb_components_file` is given.

**2. The tokenizer assigns the unknown token.** `src/boltz/data/tokenize/boltz2.py`:

```python
# Modified residues in Boltz-2 are tokenized at residue level
else:
    res_type = get_unk_token(chain)
```

This is the line that matters. Boltz-2 fixed the *granularity* — Boltz-1
emitted one token per atom, and the comment records the change — but kept the
unknown token. So a fix aimed at modified-residue handling shipped while the
representation stayed anonymous.

Note what the same token already carries:

```python
modified=True,
...
frame_mask=False,
```

`modified=True` is the indicator. It is already computed and already fed
forward.

**3. The atom set is the free amino acid's.** `src/boltz/data/parse/schema.py`
builds a modified residue from its CCD reference conformer with no pruning of
leaving atoms, so an internal `SEP` arrives carrying `OXT` (and `HXT`) — the
terminal carboxyl of a free amino acid, chemically impossible mid-chain.
Standard residues escape only because `const.ref_atoms` is curated by hand.

This half is **not novel**: Chai-1 reported it as issue #56 and fixed it in
[PR #62](https://github.com/chaidiscovery/chai-lab/pull/62), merged
2024-09-18, with the same diagnosis, tested on PTR/SEP/TPO/ALY. Boltz still
ships what Chai fixed 27 months ago. Cite them.

## What the defect costs, measured

One peptide scaffold, positions 4 and 6 substituted and nothing else changed,
20 diffusion samples per arm per checkpoint, two checkpoints: 360 structures,
120 phosphorylated and 240 unmodified. Full table and reproduction command in
[`RESULT_geometry_n20.md`](RESULT_geometry_n20.md).

| | phosphorylated | unmodified |
|---|---|---|
| internal `OXT` | **120/120** | **0/240** |
| CA–C of the modified residue outside [1.40, 1.70] Å | **111/120** | **0/240** |
| peptide bond C–N outside [1.20, 1.50] Å | 63–68% | 0–6% |

The CA–C figure is the part we have not found reported anywhere. The bond is
stretched to a mean of **1.74–1.96 Å against an ideal of 1.525**, and the
violation sits on the modified residue itself in every case, never on a
neighbour. It is the same defect as the `OXT` seen from the other side: C is
the carbonyl carbon that carries the spurious oxygen, and the residue inherits
a free carboxylate's geometry along with the extra atom.

Arms substituting **Asp** and **Glu** — which carry the phosphate's negative
charge on residues Boltz types normally — show zero `OXT` and zero CA–C
violations on both checkpoints. The pathology tracks how the residue is
represented, not what charge it carries.

Two things the data do **not** support, stated here so they are not read into
the above: heavy-atom clashes carry no signal (phosphorylated 0–3.3% against
unmodified 2.5–8.3%; on the fine-tuned checkpoint the unmodified arms clash
more), and "zero out-of-range peptide bonds in unmodified predictions" holds
only on the pretrained checkpoint.

## Proposed change

1. In `scripts/process/ccd.py`, carry `mon_nstd_parent_comp_id` and
   `_chem_comp.type` through onto the molecule as properties. Two
   `SetProp` calls beside the existing one; the cache format already stores
   properties, so nothing downstream breaks.
2. In `src/boltz/data/tokenize/boltz2.py`, where a modified residue declares a
   parent that is a standard residue of the chain's own molecule type, set
   `res_type` to that parent's token instead of the unknown token. Leave
   `modified=True` exactly as it is. Fall back to the unknown token when no
   parent is declared, so components outside the standard alphabets are
   unaffected.
3. In `src/boltz/data/parse/schema.py`, drop the leaving atoms (`OXT`, `HXT`)
   for a residue in an internal position, as Chai-1's PR #62 does.

Item 3 is independent of 1 and 2 and worth filing on its own; it is a chemistry
bug with a known fix in a sibling project. Items 1 and 2 together are the
representation change.

### The index hazard, for whoever implements item 3

Dropping or reordering a modified residue's atoms **must** remap every
index-bearing field built against the original CCD atom order: the bond list
and all six `*_constraints`. In our own implementation of this patch, passing
them through unchanged aliased the indices — for `SEP`, index 2 meant `CB`
before the filter and `C` after — and the top index ran past the residue into
the next one, because `schema.py` adds `atom_idx` to make these absolute. It
distorted precisely the bond geometry the experiment measures, and silently.
Our fix is in `patches/parent_typing.py`; the remap is the part to copy.

## Why the representation change is the right one, not just a smaller fix

Phospho-Tune ([Glukhov et al., 2024](https://www.biorxiv.org/content/10.1101/2024.02.29.582580v1))
is AlphaFold2-based, and AF2 has no `SEP`/`TPO`/`PTR` alphabet entry. Its
sequence therefore carries the parent residue, with phosphorylation entering
through a separate channel — parent identity plus an indicator, modelling no
phosphate atoms at all. That design is reported to raise peptide lDDT
substantially over stock AlphaFold.

Boltz-2 already has the indicator (`modified=True`) and already has the atoms.
It is missing only the identity, which is the one component Phospho-Tune shows
is doing work. That is the argument for item 2 over a cosmetic fix.

Phospho-Tune's own ablation also supplies the risk to watch: with its
disambiguating signal removed, the model placed the phosphate on the wrong
serine. Parent typing without a usable indicator can therefore cause **register
errors** in peptides containing several S/T/Y. Boltz-2's `modified=True` is
per-residue rather than global, which should avoid this, but any evaluation of
the change should stratify by S/T/Y count rather than assume it.

## Open question before filing

Whether to file items 1+2 and item 3 as one issue or two. Item 3 is
uncontroversial, has prior art, and needs no judgement call. Items 1+2 change a
representation and will attract an argument about whether the unknown token is
deliberate. Filing item 3 first establishes the chemistry claim with the
maintainers before the representation argument starts.

## Version verification (local, 2026-12-11)

Checked against a fresh clone of `jwohlwend/boltz` rather than source read in a browser, because this claim is load-bearing and the project's own experiments run on a pinned v1.0.0.

- **Our tree:** tag `v1.0.0`, `drop_leaving_atoms` **absent** — a pre-PR-93 checkout. This is a deliberate pin: the fine-tuning checkpoints and `patches/boltz-v1.0.0-training-path.patch` are built against it, so bumping mid-stream invalidates every checkpoint comparison. It is also why the OXT/CA-C geometry result is a v1.0.0 artifact and is withdrawn.
- **Current main:** `b1ebfc4`, version **2.2.1**.
  - Geometric channel **FIXED**: `src/boltz/data/parse/schema.py:852` passes `drop_leaving_atoms=True` unconditionally; line 721 drops any atom whose CCD `leaving_atom` flag is set.
  - Naming channel **STILL OPEN**: `src/boltz/data/tokenize/boltz2.py:309-311` reads

    ```python
    # Modified residues in Boltz-2 are tokenized at residue level
    else:
        res_type = get_unk_token(chain)
    ```

    The comment announces the granularity fix and the next line discards the identity.
  - `const.canonical_tokens` has exactly **21** entries: the 20 standard residues plus `UNK`. No non-standard residue can be named.

**Known limit of the experimental evidence.** Every typing arm in this project ran on patched v1.0.0, a tree carrying *both* defects. Source inspection establishes that identity is still discarded on v2.2.1; it does not establish that the clash effect (24/60 sham vs 0/60 treatment, `RESULT_typing_arms.md`) survives the leaving-atom fix, since it could be an interaction with the leaving atoms rather than identity alone. The **prune arm** is the control for exactly this: dropping the leaving atoms while keeping the residue typed `UNK` reproduces v2.2.1's behaviour inside our pinned tree. If the clash signal persists between prune and treatment, the effect stands on identity alone.
