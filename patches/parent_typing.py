#!/usr/bin/env python3
"""Parent-residue typing for modified residues in Boltz-1. Applied in place.

THE HYPOTHESIS, STATED BEFORE THE EXPERIMENT RUNS.

Boltz tokenizes a non-standard residue one token per atom, each typed UNK with
`mask_frame = False` (`tokenize/boltz.py:73` branches on `res["is_standard"]`,
`featurizer.py:745` rejects any token with `atom_num < 3`). So a phosphoserine
has no residue identity, no local frame, and no backbone connectivity. The
measured consequence, as COMMITTED in reports/RESULT_chem_intervention.md
(table at lines 40-48, n=5 samples per arm, bond range 1.20-1.45 A): an internal
terminal carboxyl oxygen in 5/5 samples of all three phospho arms against 0 of
20 samples across four non-phospho arms, with 3, 3 and 8 out-of-range peptide
bonds in those same phospho arms.

Larger n=20 runs exist but their geometry is NOT tabulated in any committed
report, so the stronger figures (60/60, 0/120, 68%) are deliberately NOT quoted
here. Commit that audit before using them anywhere.

Parent typing types SEP as a serine, TPO as a threonine, PTR as a tyrosine. It
is PARAMETER-FREE: it reuses the parent's existing embedding row, adds no
vocabulary entries and needs no retraining, so it runs on both existing
checkpoints today.

WHAT THIS PATCH ACTUALLY BUYS, CORRECTED AFTER A LITERATURE CHECK. An earlier
version of this docstring said the point was to "gain the frame". That is wrong
for THIS pipeline, and the correction matters enough to state at the top:

  1. RESIDUE IDENTITY (real, and the whole point). res_type stops being UNK, so
     the trunk embedding knows the residue is serine-like. This is the only
     mechanism by which the patch can change the trunk's behaviour here.
  2. OXT PRUNING (real, and a separate effect). The curated atom list drops the
     free-monomer terminal carboxyl. See below.
  3. THE FRAME (INERT for us). Boltz's own tokenizer comments the protein frame
     as "only used for templates" (boltz2.py, standard-residue branch, verified
     on main), and Boltz-1's confidence/PAE head never reads a frame feature --
     PAE comes from the pair representation and predicted coordinates. We run
     TEMPLATE-FREE, so restoring the frame buys nothing. Do not claim it does.

This makes the arm structure a cleaner decomposition than first intended, and
it is the reason to keep all three arms rather than two:

     off -> sham        OXT pruning + WRONG identity
     off -> treatment   OXT pruning + RIGHT identity
     sham -> treatment  IDENTITY ALONE (atom lists identical, OXT pruned in both)

The sham-to-treatment contrast is the clean identity experiment. The
off-to-anything contrast conflates identity with OXT pruning.

PRIOR ART, WHICH DEMOTES ONE CLAIM AND SHARPENS ANOTHER.

  - The OXT problem is NOT a discovery. chai-lab issue #56 (Sep 2024) reports it
    for PTR/SEP/TPO/ALY with the same diagnosis -- the CCD entry is a free
    C-terminal residue -- and chai-lab PR #62, "Remove OXT atom in non-standard
    residues", merged 2024-09-18, fixed it. Verified both directly. Our finding
    is that Boltz still ships what Chai fixed 27 months ago. Worth an upstream
    issue; not a headline.
  - Boltz-2 ALREADY abandoned per-atom tokenization: boltz2.py carries the
    comment "# Modified residues in Boltz-2 are tokenized at residue level"
    (verified on main). So "Boltz tokenizes PTMs per atom" describes Boltz-1
    only, and any writeup must say so.
  - What survives, and is stronger for being current: even Boltz-2, having fixed
    tokenization, still sets res_type = get_unk_token(chain) and frame_mask =
    False for a modified residue (verified on main). The IDENTITY gap is live in
    the current release. That is the gap this patch closes, and the upstream
    patch worth filing is against Boltz-2's residue-level branch.

A PRE-REGISTERED RISK, from Phospho-Tune (bioRxiv 2024.02.29.582580). That
method is AF2-based and therefore IS parent typing plus a binary phospho mask,
with no phosphate atoms at all. Its ablation reports that removing the mask made
the model place the WRONG serine at the phosphosite, and moving the mask two
positions caused a misalignment. So parent typing without a disambiguating
signal can produce REGISTER errors in peptides containing several S/T/Y. We keep
the phosphate atoms, which is a stronger disambiguator than their mask, so this
is a risk rather than a refutation -- but it is cheap to test and should be
tested rather than discovered: stratify the phospho records by S/T/Y count and
compare register error across arms.

**Typing a phosphoserine as a serine is chemically false.** The prediction is
therefore a DISSOCIATION, not an improvement: backbone geometry should become
valid while the phosphate's own local chemistry may get worse, because the
residue is now declared to be something it is not. That dissociation is the
measurement. A result where backbone violations go to zero and phosphate
contact geometry degrades is the hypothesis confirmed, not a failure.

HONEST NOTE ON WHAT IS TRADED. Parent typing does NOT keep the per-atom tokens.
The standard-residue branch of the tokenizer emits ONE token per residue with
`atom_num = res["atom_num"]` (all its atoms), so the ~10 atom tokens of a SEP
collapse into a single residue token. That is the same token trade as expanding
the vocabulary; what parent typing avoids is new, untrained embedding rows. A
frame is a property of a token, so there is no arrangement that keeps ten
tokens and gains one frame.

WHY OXT MATTERS, AND WHY THIS IS ALSO THE FIX FOR IT. Read from the live CCD
cache, the SEP entry is

    N CA CB OG C O OXT P O1P O2P O3P H H2 HA HB2 HB3 HXT HOP2 HOP3

OXT and HXT are the FREE AMINO ACID's terminal carboxyl. A non-standard residue
takes its atom set from this monomer entry and nothing prunes the leaving atoms
when the residue is internal to a chain. Standard residues escape only because
`const.ref_atoms["SER"]` is a curated list that omits OXT. The atom lists below
are curated the same way, so parent typing removes the internal-OXT violation
by construction rather than as a side effect.

ARMS.
  treatment : SEP -> SER, TPO -> THR, PTR -> TYR.  Right frame, right identity.
  sham      : SEP -> TRP, TPO -> TRP, PTR -> TRP.  Right frame, WRONG identity,
              identical atom list and so identical geometry handling. This is
              what separates "needs a frame" from "needs the right identity",
              and a sham *token* cannot do it, because a new token has no
              trained identity at all.
  off       : upstream behaviour, unchanged.

Select with the environment variable BOLTZ_PARENT_TYPING = off | treatment | sham.
Default off, so an unset environment reproduces upstream exactly.
"""
from __future__ import annotations

import io
import pathlib
import sys

# Heavy atoms only, N/CA/C first so the featurizer's frame indices (0, 1, 2)
# land on N, CA, C exactly as they do for a standard residue. OXT deliberately
# absent. Hydrogens deliberately absent, matching const.ref_atoms convention.
# NOTE: the applied values live in the SHIM string below, which is what gets
# inserted into const.py. They are deliberately NOT duplicated here: an
# earlier version kept a second copy, and two copies of one table drift.

SHIM = '''
# ---------------------------------------------------------------------------
# LOCAL PATCH: parent-residue typing for modified residues.
# See patches/parent_typing.py for the hypothesis, the arms, and the reason
# OXT is pruned. Parameter-free: reuses the parent's embedding row, adds no
# vocabulary entries, needs no retraining. Off unless BOLTZ_PARENT_TYPING is
# set, so an unset environment reproduces upstream byte for byte.
import os as _pt_os

PARENT_TYPING_MODE = _pt_os.environ.get("BOLTZ_PARENT_TYPING", "off").lower()

PARENT_TYPING_REF_ATOMS = {
    "SEP": ["N", "CA", "C", "O", "CB", "OG", "P", "O1P", "O2P", "O3P"],
    "TPO": ["N", "CA", "C", "O", "CB", "OG1", "CG2", "P", "O1P", "O2P", "O3P"],
    "PTR": ["N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ",
            "OH", "P", "O1P", "O2P", "O3P"],
}
_PT_TREATMENT = {"SEP": "SER", "TPO": "THR", "PTR": "TYR"}
_PT_SHAM = {"SEP": "TRP", "TPO": "TRP", "PTR": "TRP"}


def parent_typing_target(code):
    """Standard residue a modified code should be TYPED as, or None.

    None in `prune` mode: that arm keeps upstream's unknown typing and changes
    the ATOM SET only.
    """
    if PARENT_TYPING_MODE == "treatment":
        return _PT_TREATMENT.get(code)
    if PARENT_TYPING_MODE == "sham":
        return _PT_SHAM.get(code)
    return None


def parent_typing_atoms(code):
    """Curated atom list for a modified code, or None to leave it alone.

    This is what separates the two channels. The treatment and sham arms both
    retype the residue AND prune the leaving atoms, so neither of them can say
    which change did the work. `prune` applies the atom filter with upstream's
    unknown typing untouched, which isolates the atom set; comparing prune
    against treatment then isolates identity.

    Without this arm the geometry result cannot be told apart from boltz issue
    #94 (leaving atoms retained), which upstream fixed in PR #93 on 2025-05-09
    and which the vendored v1.0.0 checkout predates.
    """
    if PARENT_TYPING_MODE in ("treatment", "sham", "prune"):
        return PARENT_TYPING_REF_ATOMS.get(code)
    return None


# Register the curated atom orders so the featurizer's standard-protein branch
# finds them and frame indices 0/1/2 resolve to N/CA/C. The residue keeps its
# own atom list -- only res_type changes between arms -- so treatment and sham
# differ ONLY in declared identity, which is the point of the sham.
if PARENT_TYPING_MODE in ("treatment", "sham", "prune"):
    for _code, _atoms in PARENT_TYPING_REF_ATOMS.items():
        ref_atoms[_code] = list(_atoms)
        res_to_center_atom[_code] = "CA"
        res_to_disto_atom[_code] = "CB"
# ---------------------------------------------------------------------------
'''


def patch_const(root: pathlib.Path) -> bool:
    p = root / "boltz-src/src/boltz/data/const.py"
    s = io.open(p, encoding="utf-8").read()
    if "PARENT_TYPING_MODE" in s:
        print("  const.py: already patched")
        return False
    anchor = "res_to_disto_atom_id = {"
    if anchor not in s:
        anchor_alt = "res_to_center_atom_id = {"
        if anchor_alt not in s:
            raise SystemExit("const.py: no anchor for the shim")
        anchor = anchor_alt
    i = s.index(anchor)
    s = s[:i] + SHIM.lstrip("\n") + "\n" + s[i:]
    io.open(p, "w", encoding="utf-8").write(s)
    print("  const.py: shim inserted")
    return True


def patch_schema(root: pathlib.Path) -> bool:
    p = root / "boltz-src/src/boltz/data/parse/schema.py"
    s = io.open(p, encoding="utf-8").read()
    if "parent_typing_target" in s:
        print("  schema.py: already patched")
        return False
    old = """    unk_prot_id = const.unk_token_ids["PROTEIN"]
    return ParsedResidue(
        name=name,
        type=unk_prot_id,"""
    if s.count(old) != 1:
        raise SystemExit(f"schema.py: {s.count(old)} matches for the UNK return")
    new = '''    unk_prot_id = const.unk_token_ids["PROTEIN"]
    # LOCAL PATCH: parent-residue typing. A modified residue whose code has a
    # declared parent is returned as a STANDARD residue typed as that parent,
    # so tokenize/boltz.py takes the residue branch and the featurizer assigns
    # a real N/CA/C frame. Parameter-free; see patches/parent_typing.py.
    _pt = const.parent_typing_target(name)
    _pt_atoms = const.parent_typing_atoms(name)
    if _pt_atoms is not None:
        import dataclasses
        _order = {a: i for i, a in enumerate(const.ref_atoms[name])}
        _keep = [a for a in atoms if a.name in _order]
        _keep.sort(key=lambda a: _order[a.name])
        # A declared atom name that does not exist in the CCD entry would be
        # dropped here in silence, and the residue would be built short by one
        # atom with no error anywhere -- the precise failure this whole patch
        # exists to remove, reintroduced one level down. The lists were checked
        # against the CCD cache on 2026-12-11: SEP 11 heavy atoms, TPO 12, PTR
        # 17, each declaring all of them but OXT, so nothing is missing today.
        # The guard is for the next residue someone adds.
        if len(_keep) != len(_order):
            _missing = [a for a in _order if a not in {x.name for x in _keep}]
            raise ValueError(
                "parent typing: %s declares %d atoms in "
                "PARENT_TYPING_REF_ATOMS but only %d were found in the CCD "
                "entry; absent: %s. Fix the name list in "
                "patches/parent_typing.py -- going on would silently build "
                "the residue short."
                % (name, len(_order), len(_keep), ", ".join(_missing)))
        _idx = {a.name: i for i, a in enumerate(_keep)}
        if "CA" in _idx and "N" in _idx and "C" in _idx:
            # CRITICAL: `bonds` and all six constraint families were built
            # above against idx_map, i.e. POSITIONS IN `atoms` (the unfiltered
            # CCD heavy-atom order). We have just dropped OXT and re-sorted
            # into the curated order, so every one of those indices is now
            # stale: for SEP, old index 2 meant CB and now means C, and the
            # top index runs past the residue's new atom count. Because the
            # parser later makes these absolute by adding atom_idx, an
            # overflow does NOT raise -- it silently lands on the first atom
            # of the NEXT residue, so a bounds constraint would tie this
            # phosphate to the following residue's backbone N.
            #
            # That matters precisely because this experiment's readout IS
            # peptide-bond geometry, and rdkit_bounds_constraints is what the
            # diffusion steering potentials use to enforce bond geometry. An
            # unremapped run would distort the quantity it set out to measure,
            # and would distort treatment and sham DIFFERENTLY because their
            # atom lists differ in length -- destroying the identity-only
            # control. Remap, and drop anything touching a removed atom.
            _remap = {}
            for _old, _a in enumerate(atoms):
                _new = _idx.get(_a.name)
                if _new is not None:
                    _remap[_old] = _new

            def _remap_idxs(items):
                if not items:
                    return items
                out = []
                for it in items:
                    old = tuple(it.atom_idxs)
                    if any(o not in _remap for o in old):
                        continue          # touches a dropped atom (OXT/HXT)
                    out.append(dataclasses.replace(
                        it, atom_idxs=tuple(_remap[o] for o in old)))
                return out

            _bonds = []
            for _b in (bonds or []):
                if _b.atom_1 in _remap and _b.atom_2 in _remap:
                    _bonds.append(dataclasses.replace(
                        _b, atom_1=_remap[_b.atom_1],
                        atom_2=_remap[_b.atom_2]))

            if _pt is None:
                # prune-only arm: upstream's unknown typing and upstream's
                # non-standard handling (per-atom tokens, no frame), with the
                # free-monomer leaving atoms removed and every index remapped.
                return ParsedResidue(
                    name=name,
                    type=unk_prot_id,
                    atoms=_keep,
                    bonds=_bonds,
                    idx=res_idx,
                    atom_center=0,
                    atom_disto=0,
                    orig_idx=None,
                    is_standard=False,
                    is_present=True,
                    rdkit_bounds_constraints=_remap_idxs(
                        rdkit_bounds_constraints),
                    chiral_atom_constraints=_remap_idxs(
                        chiral_atom_constraints),
                    stereo_bond_constraints=_remap_idxs(
                        stereo_bond_constraints),
                    planar_bond_constraints=_remap_idxs(
                        planar_bond_constraints),
                    planar_ring_5_constraints=_remap_idxs(
                        planar_ring_5_constraints),
                    planar_ring_6_constraints=_remap_idxs(
                        planar_ring_6_constraints),
                )
            return ParsedResidue(
                name=name,
                type=const.token_ids[_pt],
                atoms=_keep,
                bonds=_bonds,
                idx=res_idx,
                atom_center=_idx["CA"],
                atom_disto=_idx.get("CB", _idx["CA"]),
                orig_idx=None,
                is_standard=True,
                is_present=True,
                rdkit_bounds_constraints=_remap_idxs(rdkit_bounds_constraints),
                chiral_atom_constraints=_remap_idxs(chiral_atom_constraints),
                stereo_bond_constraints=_remap_idxs(stereo_bond_constraints),
                planar_bond_constraints=_remap_idxs(planar_bond_constraints),
                planar_ring_5_constraints=_remap_idxs(planar_ring_5_constraints),
                planar_ring_6_constraints=_remap_idxs(planar_ring_6_constraints),
            )
    return ParsedResidue(
        name=name,
        type=unk_prot_id,'''
    s = s.replace(old, new)
    io.open(p, "w", encoding="utf-8").write(s)
    print("  schema.py: parent-typing branch inserted")
    return True


def main() -> int:
    root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ".")
    if not (root / "boltz-src/src/boltz/data/const.py").is_file():
        raise SystemExit(f"no boltz-src under {root.resolve()}")
    print(f"patching {root.resolve()}")
    patch_const(root)
    patch_schema(root)
    print("\ndone. Select an arm with:")
    print("  BOLTZ_PARENT_TYPING=off        upstream behaviour (default)")
    print("  BOLTZ_PARENT_TYPING=treatment  SEP->SER, TPO->THR, PTR->TYR")
    print("  BOLTZ_PARENT_TYPING=sham       all three -> TRP, wrong identity")
    print("  BOLTZ_PARENT_TYPING=prune      UNK typing kept, leaving atoms "
          "dropped")
    print("\nRegenerate patches/boltz-v1.0.0-training-path.patch afterwards, or")
    print("the repo's own recreation recipe will revert this.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
