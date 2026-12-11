#!/usr/bin/env python3
"""How many post-translational modifications can a co-folding model NAME?

WHY THIS EXISTS. Every chemical result in this project is one peptide scaffold
with two substituted positions -- a case report. The mechanism it describes is
not specific to phosphoserine or to MHC: a modified residue reaches the network
as atoms but not as an identity, because the model's residue alphabet has no
entry for it. If that is right, the deficit applies to every modified residue
in the PDB, and the size of that set is a fact about the field rather than
about one experiment.

So this counts. For every component in the PDB's Chemical Component Dictionary
that is a peptide-linking residue, it asks three questions:

  1. Does the model's residue alphabet contain it?  (`const.tokens`)
  2. Does the model carry a curated atom set for it? (`const.ref_atoms`)
  3. Does its CCD entry carry the free amino acid's LEAVING ATOMS -- OXT, HXT,
     or a terminal H2 -- which are chemically impossible on an internal
     residue and which nothing in the parser prunes?

and whether the PDB declares a standard parent residue
(`_chem_comp.mon_nstd_parent_comp_id`), because that is the field a fix would
use and it is maintained by the PDB rather than by us.

INPUT is the CCD itself, components.cif.gz, from
<https://files.wwpdb.org/pub/pdb/data/monomers/components.cif.gz>. It is
downloaded data, so it is parsed here by field name and never executed; run
this with `python3 -I` and pass the path as an argument.

Usage:
  python3 -I scripts/ptm_census.py <components.cif.gz> [--boltz-const <const.py>]
"""
from __future__ import annotations

import argparse
import gzip
import pathlib
import re
import sys

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}
# Atoms that exist only on a FREE amino acid. OXT/HXT are the terminal
# carboxyl; they cannot be present on a residue in the middle of a chain.
LEAVING_ATOMS = {"OXT", "HXT"}


def unquote(tok: str) -> str:
    if len(tok) >= 2 and tok[0] == tok[-1] and tok[0] in "'\"":
        return tok[1:-1]
    return tok


def iter_components(path: pathlib.Path):
    """Yield one dict per CCD component, streaming.

    components.cif is ~1 GB uncompressed, so it is never held whole. Each
    component is a `data_<id>` block; within it the single-value
    `_chem_comp.*` items and the `_chem_comp_atom` loop are all that is read.
    """
    opener = gzip.open if path.suffix == ".gz" else open
    cur = None
    in_atom_loop = False
    atom_cols: list[str] = []
    collecting_loop_header = False

    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("data_"):
                if cur:
                    yield cur
                cur = {"id": line.strip()[5:], "atoms": set(), "type": "",
                       "parent": "", "name": ""}
                in_atom_loop = False
                atom_cols = []
                continue
            if cur is None:
                continue
            s = line.strip()

            if s == "loop_":
                in_atom_loop = False
                collecting_loop_header = True
                atom_cols = []
                continue

            if collecting_loop_header and s.startswith("_"):
                atom_cols.append(s.split()[0])
                continue
            if collecting_loop_header:
                collecting_loop_header = False
                in_atom_loop = any(
                    c.startswith("_chem_comp_atom.") for c in atom_cols)
                if in_atom_loop:
                    try:
                        cur["_atom_id_col"] = atom_cols.index(
                            "_chem_comp_atom.atom_id")
                    except ValueError:
                        in_atom_loop = False
                # fall through: this line is the loop's first data row

            if in_atom_loop:
                if s.startswith("_") or s == "#" or not s:
                    in_atom_loop = False
                    continue
                f = s.split()
                i = cur.get("_atom_id_col", 1)
                if len(f) > i:
                    cur["atoms"].add(unquote(f[i]).upper())
                continue

            if s.startswith("_chem_comp."):
                parts = s.split(None, 1)
                key = parts[0].split(".", 1)[1]
                val = unquote(parts[1].strip()) if len(parts) > 1 else ""
                if key == "type":
                    cur["type"] = val.upper()
                elif key == "mon_nstd_parent_comp_id":
                    cur["parent"] = val.upper()
                elif key == "name":
                    cur["name"] = val
    if cur:
        yield cur


def parse_list(const_text: str, name: str) -> list[str]:
    """Extract a flat python collection-of-strings literal named `name`.

    Accepts a list or a set literal, because the alphabets being compared are
    written differently per project: Boltz uses `tokens = [...]`, Chai uses
    `standard_residue_pdb_codes = {...}`. Reading both here keeps the census
    reproducible instead of hand-counted.
    """
    for open_c, close_c in (("\\[", "\\]"), ("\\{", "\\}")):
        m = re.search(rf"^{name}\s*(?::[^=]+)?=\s*{open_c}(.*?)\n{close_c}",
                      const_text, re.S | re.M)
        if m:
            return re.findall(r"[\"']([^\"']+)[\"']", m.group(1))
    return []


def parse_ref_atom_keys(const_text: str) -> set[str]:
    m = re.search(r"^ref_atoms\s*(?::[^=]+)?=\s*\{(.*?)\n\}", const_text,
                  re.S | re.M)
    if not m:
        return set()
    # Keys are at one indent level: `    "SER": [...]`
    return set(re.findall(r"^\s{4}[\"']([A-Z0-9]+)[\"']\s*:", m.group(1),
                          re.M))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("ccd", type=pathlib.Path,
                    help="components.cif or components.cif.gz from the PDB")
    ap.add_argument("--boltz-const", type=pathlib.Path, default=None,
                    help="a Boltz const.py; its `tokens` and `ref_atoms` are "
                         "read as the model's residue alphabet and curated "
                         "atom sets")
    ap.add_argument("--label", default="boltz",
                    help="name for the model column")
    ap.add_argument("--alphabet-names", default="canonical_tokens,tokens",
                    help="comma-separated names of the collections in the "
                         "given file that make up the residue alphabet. "
                         "Chai writes its as standard_residue_pdb_codes.")
    a = ap.parse_args()

    tokens: set[str] = set()
    ref_atoms: set[str] = set()
    if a.boltz_const:
        txt = a.boltz_const.read_text()
        tokens = set()
        for nm in a.alphabet_names.split(","):
            tokens |= set(parse_list(txt, nm.strip()))
        ref_atoms = parse_ref_atom_keys(txt)
        print(f"{a.label}: {len(tokens)} alphabet entries, "
              f"{len(ref_atoms)} curated atom sets", file=sys.stderr)
        if not tokens:
            print("!! could not parse an alphabet; check --boltz-const",
                  file=sys.stderr)
            return 1

    n_total = 0
    peptide: list[dict] = []
    for c in iter_components(a.ccd):
        n_total += 1
        if "PEPTIDE" in c["type"] and "LINKING" in c["type"]:
            peptide.append(c)

    nonstd = [c for c in peptide if c["id"] not in STANDARD_AA]
    with_parent = [c for c in nonstd if c["parent"]
                   and c["parent"] in STANDARD_AA]
    leaving = [c for c in nonstd if c["atoms"] & LEAVING_ATOMS]
    both = [c for c in with_parent if c["atoms"] & LEAVING_ATOMS]

    print(f"\nCCD components parsed                     {n_total:>7,}")
    print(f"peptide-linking components                {len(peptide):>7,}")
    print(f"  of those, non-standard (a PTM or variant){len(nonstd):>7,}")
    print(f"  declaring a standard parent residue     {len(with_parent):>7,}"
          f"   <- what a fix can use, from the PDB")
    print(f"  carrying free-amino-acid leaving atoms  {len(leaving):>7,}"
          f"   <- OXT/HXT on a residue that may be internal")
    print(f"  both                                    {len(both):>7,}")

    if tokens:
        unnamed = [c for c in nonstd if c["id"] not in tokens]
        uncurated = [c for c in nonstd if c["id"] not in ref_atoms]
        print(f"\n{a.label}: non-standard peptide-linking residues")
        print(f"  absent from the residue alphabet        {len(unnamed):>7,}"
              f"  ({len(unnamed) / len(nonstd):.1%})")
        print(f"  with no curated atom set                {len(uncurated):>7,}"
              f"  ({len(uncurated) / len(nonstd):.1%})")
        named = [c["id"] for c in nonstd if c["id"] in tokens]
        print(f"  present in the alphabet                 "
              f"{len(named):>7,}  {sorted(named)[:12]}")
        both_bad = [c for c in nonstd
                    if c["id"] not in tokens and c["atoms"] & LEAVING_ATOMS
                    and c["parent"] in STANDARD_AA]
        print(f"\n  unnamed AND carrying leaving atoms AND with a declared")
        print(f"  parent the model could have used:       "
              f"{len(both_bad):>7,}")

    # NOTE, because the table below is otherwise misread: EVERY free amino acid
    # monomer in the CCD carries OXT/HXT, the standard twenty included. That is
    # a property of the dictionary, not of the model. Standard residues escape
    # only because `ref_atoms` curates an atom set that excludes them. So the
    # decisive combination is "no curated atom set" AND "template has leaving
    # atoms": those residues inherit the free monomer's terminus with nothing
    # to override it.
    if tokens:
        inherit = [c for c in nonstd
                   if c["id"] not in ref_atoms and c["atoms"] & LEAVING_ATOMS]
        print(f"\n  no curated atom set AND template carries leaving atoms:")
        print(f"  (these inherit a free amino acid's terminus unopposed)")
        print(f"                                          {len(inherit):>7,}")

    print("\nthe phospho residues this project measured:")
    print("  (SER/THR/TYR carry leaving atoms too -- every CCD monomer does;")
    print("   curation is what keeps them off the standard residues)")
    idx = {c["id"]: c for c in peptide}
    for code in ("SEP", "TPO", "PTR", "SER", "THR", "TYR"):
        c = idx.get(code)
        if not c:
            print(f"  {code}: not a peptide-linking component")
            continue
        flags = []
        if tokens:
            flags.append("in alphabet" if code in tokens else "UNNAMED")
            flags.append("curated atoms" if code in ref_atoms
                         else "no curated atoms")
        lv = sorted(c["atoms"] & LEAVING_ATOMS)
        flags.append(f"leaving atoms {','.join(lv)}" if lv else "no leaving atoms")
        print(f"  {code}  parent={c['parent'] or '-':<4} "
              f"{c['name'][:34]:<34} {'; '.join(flags)}")

    # The most common PTMs by family, so the table is not just a count.
    print("\nmost-cited PTM families present in the CCD "
          "(unnamed unless marked):")
    FAMILIES = {
        "phosphorylation": ["SEP", "TPO", "PTR", "PHD", "NEP"],
        "acetylation": ["ALY", "MLY", "M3L", "AAR"],
        "methylation": ["MLZ", "MLY", "M3L", "AGM", "MEN"],
        "hydroxylation": ["HYP", "3HP", "HY3"],
        "nitration/oxidation": ["NIY", "CSO", "CSD", "OCS", "CSX"],
        "glycosylation site": ["ASN"],
        "citrullination": ["CIR"],
        "carboxylation": ["CGU"],
    }
    for fam, codes in FAMILIES.items():
        present = [c for c in codes if c in idx]
        if not present:
            continue
        marks = []
        for c in present:
            mark = c
            if tokens and c in tokens:
                mark += "*"
            if idx[c]["atoms"] & LEAVING_ATOMS:
                mark += "+"
            marks.append(mark)
        print(f"  {fam:<22} {' '.join(marks)}")
    print("  * = in the model's alphabet   + = carries leaving atoms")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
