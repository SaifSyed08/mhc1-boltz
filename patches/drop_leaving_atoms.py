#!/usr/bin/env python3
"""Port the UPSTREAM fix for spurious leaving atoms on non-canonical residues.

WHY THIS EXISTS. Boltz-1 v1.0.0 builds a non-standard residue from its CCD
entry, and a CCD entry is a FREE MOLECULE: it carries the atoms that leave when
the residue is polymerised. For SEP/TPO/PTR those are flagged in our own cached
CCD as exactly `OXT, H2, HXT`. v1.0.0 keeps them, so every mid-chain SEP gets a
second carboxyl oxygen it should not have -- measured in our own runs as an
internal OXT on 20/20 samples and a C(i)-N(i+1) bond stretched to 1.46-1.59 A
(worst 0.79 A, i.e. merged atoms). See RESULT_chem_direction_n20.md.

THIS IS NOT MY FIX. It is upstream's, cherry-picked:
  1e72e12  benf549, 2024-12-06  drop atoms named OXT for non-canonical residues
  700826c  benf549, 2025-06-10  generalise it to the CCD's `leaving_atom` flag
  f8dcf73  merged to main 2025-06-11 (PR #349)

WHY WE DO NOT JUST PULL UPSTREAM, which is the obvious question:
  * The fix landed on main on 2025-06-11. Our tag, v1.0.0, is 2025-04-26, so
    the fix post-dates it even though the commit was authored in Dec 2024 --
    the PR sat open for six months.
  * Everything on upstream main after v1.0.0 is the **Boltz-2** line: a
    different architecture, a different checkpoint, and a different paper.
    Pulling it would not upgrade this project, it would replace the model that
    all 75 reports, the 0.728 A held-out figure and every baseline are measured
    on. That is a different experiment, not a newer version of this one.
  * boltz-src carries eight locally modified files of our own, schema.py among
    them -- the very file the fix touches. A merge conflicts exactly there.
So: take the 9 lines, leave the rest. Our cached CCD already carries the
`leaving_atom` property (verified: SEP/TPO/PTR each flag OXT, H2, HXT), so the
GENERALISED version applies directly and is strictly better than the
name-matching one.

WHY NOT JUST USE `BOLTZ_PARENT_TYPING=prune`, which also removes the OXT: prune
additionally re-registers `ref_atoms` and retypes the residue, which is a far
larger intervention and is why "typing damages placement, cause UNKNOWN" is
still an open item. This patch removes ONLY the chemically wrong atoms. It does
not retype anything and it does not touch tokenisation -- the SEP keeps its
per-atom tokens.

ENV-GATED AND DEFAULT OFF: `BOLTZ_DROP_LEAVING_ATOMS=1` turns it on -- that
exact string, because `bool()` of any non-empty value would make `=0` enable it.
Default off so every existing baseline keeps reproducing; a harness default is
an input I chose, including the ones I never typed.

*** USE A FRESH out_dir WHENEVER YOU FLIP THIS FLAG. ***
This patch acts at PARSE time, and parsing is CACHED: `boltz-src/src/boltz/
main.py:352-369` skips it entirely when `<out_dir>/processed/manifest.json`
already covers the input ids, logging "All examples in data are processed". So
running with the flag on against a reused out_dir silently reuses the OLD
11-atom SEP while the log says the flag is set -- a wrong number with no error,
which is this project's single most repeated failure. Either use a new out_dir
or delete `<out_dir>/processed/` first, and verify the SEP atom count in the
output rather than trusting the flag.

APPLIED ONLY AT THE POLYMER CALL SITE. parse_ccd_residue has three callers: the
non-standard-residue branch of parse_polymer (correct -- a mid-chain residue has
polymerised), and two ligand paths (wrong -- a free ligand keeps its leaving
atoms). Passing the flag at all three would corrupt ligand parsing.

ESTABLISHED BY AUDIT 2026-12-12, so that nobody re-derives it:
  * `leaving_atom` is type **bool** on all 43,222 cached CCD entries with zero
    atoms lacking it, so `int()` cannot throw and the `.get(..., 0)` default is
    right. Upstream's bare `GetProp` would KeyError on a differently built CCD.
  * `RemoveHs` already strips H2 and HXT upstream of this, so in practice only
    OXT is dropped: **SEP 11->10, TPO 12->11, PTR 17->16** heavy atoms.
  * `is_standard` stays False and the residue `type` is unchanged, so per-atom
    tokenisation is PRESERVED; the token count simply falls by one per residue.
  * Bonds and all four constraint helpers already gate on `in idx_map`, and the
    max bond/constraint index stays in range after the drop.
  * With `BOLTZ_PARENT_TYPING=prune|treatment` the output is **byte-identical**
    with this flag on or off -- the two patches compose as a strict no-op. So
    this patch is what gives "OXT removed WITHOUT retyping", which `prune`
    cannot do, and that is the only configuration in which it changes anything.

Usage:  python3 patches/drop_leaving_atoms.py <repo-root>
Idempotent; refuses rather than double-applying.
"""
from __future__ import annotations
import sys
from pathlib import Path

SIG_OLD = """def parse_ccd_residue(
    name: str,
    ref_mol: Mol,
    res_idx: int,
) -> Optional[ParsedResidue]:"""
SIG_NEW = """def parse_ccd_residue(
    name: str,
    ref_mol: Mol,
    res_idx: int,
    drop_leaving_atoms: bool = False,
) -> Optional[ParsedResidue]:"""

LOOP_OLD = """    for i, atom in enumerate(ref_mol.GetAtoms()):
        # Get atom name, charge, element and reference coordinates
        atom_name = atom.GetProp("name")
        charge = atom.GetFormalCharge()"""
LOOP_NEW = """    for i, atom in enumerate(ref_mol.GetAtoms()):
        # Get atom name, charge, element and reference coordinates
        atom_name = atom.GetProp("name")

        # UPSTREAM FIX, cherry-picked from 700826c (PR #349, merged after our
        # v1.0.0 tag). A CCD entry is a FREE molecule, so it carries the atoms
        # that leave on polymerisation -- for SEP/TPO/PTR exactly OXT, H2, HXT.
        # Keeping them puts a second carboxyl oxygen on every mid-chain
        # phospho-residue and stretches the following peptide bond. Only the
        # polymer call site passes this; ligands must keep their leaving atoms.
        if drop_leaving_atoms and int(atom.GetPropsAsDict().get(
                "leaving_atom", 0)):
            continue

        charge = atom.GetFormalCharge()"""

CALL_OLD = """        if res_corrected not in ref_res:
            ref_mol = components[res_corrected]
            residue = parse_ccd_residue(
                name=res_corrected,
                ref_mol=ref_mol,
                res_idx=res_idx,
            )"""
CALL_NEW = """        if res_corrected not in ref_res:
            ref_mol = components[res_corrected]
            residue = parse_ccd_residue(
                name=res_corrected,
                ref_mol=ref_mol,
                res_idx=res_idx,
                # env-gated so existing baselines keep reproducing.
                # `== "1"` and NOT bool(): bool() of any non-empty string is
                # True, so BOLTZ_DROP_LEAVING_ATOMS=0 would silently ENABLE
                # this and a run meant as a baseline would get 10-atom SEP.
                # Every other gate in this tree uses == "1" or a default string.
                drop_leaving_atoms=(
                    os.environ.get("BOLTZ_DROP_LEAVING_ATOMS") == "1"),
            )"""


def main(root: str) -> int:
    p = Path(root) / "boltz-src/src/boltz/data/parse/schema.py"
    if not p.exists():
        print(f"!! not found: {p}")
        return 1
    s = p.read_text()
    if "drop_leaving_atoms" in s:
        print("already applied; refusing to double-apply")
        return 0
    for old, new, what in ((SIG_OLD, SIG_NEW, "signature"),
                           (LOOP_OLD, LOOP_NEW, "atom loop"),
                           (CALL_OLD, CALL_NEW, "polymer call site")):
        if s.count(old) != 1:
            print(f"!! {what}: found {s.count(old)} matches, need exactly 1 "
                  f"-- refusing to guess")
            return 1
        s = s.replace(old, new)
    if "\nimport os" not in s and "\nimport os\n" not in s:
        # the call site reads os.environ; make sure the import is there
        lines = s.split("\n")
        for i, l in enumerate(lines):
            if l.startswith("import ") or l.startswith("from "):
                lines.insert(i, "import os")
                break
        s = "\n".join(lines)
    p.write_text(s)
    print(f"applied to {p}")
    print("  BOLTZ_DROP_LEAVING_ATOMS=1 to enable (default OFF)")
    print("  now register the state -- BOTH steps, or every job exits 1 at")
    print("  the patch-state guard while you believe it is declared:")
    print("    git -C boltz-src diff > "
          "patches/boltz-src-with-leaving.expected.diff")
    print("    # then add this branch to scripts/ls6_unfrozen.slurm after the")
    print("    # basin-init one (the guard has no branch for this file yet):")
    print('    #   elif [ -f patches/boltz-src-with-leaving.expected.diff ] && \\')
    print('    #        [ "$_bsrc" = "$(grep -v \'^index \' '
          'patches/boltz-src-with-leaving.expected.diff || true)" ]; then')
    print('    #       _declared="training-path + parent_typing + basin-init '
          '+ drop-leaving"')
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else "."))
