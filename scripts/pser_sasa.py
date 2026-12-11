"""Is peptide position 6 buried or exposed, and does phosphorylation change it?

Ernest's hypothesis is that Ser6 goes from buried to exposed when it gains a
phosphate. The per-position CA deviations already in the reports show that P6
*moves* 6.8 A, but a backbone deviation does not say where the side chain ended
up. This measures that directly.

Burial of a residue is

    burial = 1 - SASA(residue, in complex) / SASA(residue, peptide alone)

so 1.0 is fully occluded by the rest of the complex and 0.0 is as exposed as it
would be with the MHC removed. The reference is the *same coordinates* with the
MHC chains deleted, so the residue's own conformation is held fixed and only the
occlusion by the groove varies.

Two caveats this script prints rather than hides, both raised by audit:

  1. THE DENOMINATOR IS CONFORMATION-DEPENDENT. SASA(peptide alone) is not a
     constant across these four structures: the peptide conformations differ by
     up to 6.8 A at P6, so a residue that swings out of the groove also changes
     its own reference. Burial is therefore a ratio of two things that both move,
     and a difference in burial is not purely a change in occlusion.

  2. ALL-ATOM VS SHARED-ATOM. A phosphate adds four atoms and roughly 150 A^2 of
     surface to the residue, which flatters the all-atom number for exactly the
     structures where P6 is phosphorylated -- the comparison the hypothesis is
     about. The headline column is therefore SHARED-ATOM: only the atom names
     present in both SER and SEP (N, CA, C, O, CB, OG). The all-atom column is
     printed beside it so the gap is visible, not so it can be quoted.

Comparability: 7CIS is a 9-mer. Its position 6 is the 6th residue from the N
terminus, which is a sequence-position match to the 10-mers but not necessarily
a structural one, since one fewer residue has to span the same groove. The
script prints the register warning rather than asserting the positions are
equivalent.

Radii are stated explicitly below rather than taken from a classifier default,
because freesasa's standard classifier does not know SEP and would drop it.

Usage:
    python scripts/pser_sasa.py                     # P6 across the four
    python scripts/pser_sasa.py --position 4        # P4 instead
    python scripts/pser_sasa.py --probe 1.2         # non-default probe radius
    python scripts/pser_sasa.py --no-b2m            # occlusion by chain A only
    python scripts/pser_sasa.py --all-positions     # every peptide position
"""
import argparse
import pathlib
import sys

import freesasa
import gemmi

STRUCT_DIR = pathlib.Path.home() / "work" / "structures"

# (record, peptide chain, MHC heavy chain, b2m chain)
# Families this can be pointed at. The Zhao set is the default; the EPR set is
# the independent replication family (one 9-mer scaffold EPRSPSHSM, four
# chemistries AT P4), where RESULT_epr_family.md finds the structural A/B split
# sits at P6 and calls it unexplained. Measuring P6 burial there asks whether
# that split is the same buried/exposed phenomenon seen in the Zhao family.
FAMILIES = {
    "zhao": ["7ciq", "7cir", "7dyn", "7cis"],
    "epr":  ["7rzd", "7rzj", "7s79", "7s7d", "7s8f", "7s8a", "7s8e"],
}
RECORDS = [
    ("7ciq", "C", "A", "B"),
    ("7cir", "C", "A", "B"),
    ("7dyn", "C", "A", "B"),
    ("7cis", "C", "A", "B"),
]

# Explicit van der Waals radii, in Angstrom, keyed by element. Stated here so the
# numbers this script prints are reproducible without depending on a freesasa
# classifier version, and so SEP's phosphorus is covered at all.
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}

# Atom names shared by SER and SEP. SEP adds P, O1P/O2P/O3P (or OP1/OP2/OP3).
SHARED_SER_SEP = {"N", "CA", "C", "O", "CB", "OG"}

# Every non-standard residue that can sit on a PEPTIDE chain in this project.
#
# THIS SET CAUSES A REGISTER SHIFT IF IT IS INCOMPLETE, and it was incomplete
# until 2026-12-11. gemmi's find_tabulated_residue() returns is_amino_acid()
# False for E7P and OSE, so polymer_residues() DELETED the modified residue from
# the peptide, shifting every position at or after it by one. On 7S79 and 7S7D
# "position 6" was scored as HIS, not SER -- a different residue entirely -- and
# "position 4" as PRO rather than the modified residue. The shared-atom guard
# below happened to refuse both records because PRO and HIS carry no OG, so no
# wrong number reached a report through the default path; --all-atom had no such
# protection and would have returned a burial for HIS labelled as P6.
#
# Keep this set identical to scripts/pred_sasa_engines.py:MODIFIED. An audit
# found them divergent, which is exactly how the two scripts came to score
# different residues on the same record while both claiming the same method.
MODIFIED = {"SEP", "TPO", "PTR", "E7P", "OSE", "CIR", "FME"}


def polymer_residues(chain):
    """Residues of a chain that are part of the polymer, waters and ions dropped."""
    out = []
    for res in chain:
        if res.het_flag == "W" or res.name == "HOH":
            continue
        info = gemmi.find_tabulated_residue(res.name)
        if info is not None and not info.is_amino_acid() and res.name not in MODIFIED:
            continue
        out.append(res)
    return out


def atoms_of(residues, keep_names=None):
    """Flatten residues to (element, x, y, z), altloc A or blank, hydrogens dropped."""
    out = []
    for res in residues:
        for atom in res:
            if atom.element == gemmi.Element("H"):
                continue
            if atom.altloc not in ("", "A", "\0"):
                continue
            if keep_names is not None and atom.name not in keep_names:
                continue
            out.append((atom.element.name.upper(), atom.pos.x, atom.pos.y, atom.pos.z))
    return out


def sasa_per_atom(atoms, probe):
    """freesasa over explicit coordinates and radii. Returns a list of areas."""
    coords, radii = [], []
    for element, x, y, z in atoms:
        if element not in RADII:
            sys.exit(f"ERROR: no radius for element {element!r}. Add it to RADII.")
        coords.extend((x, y, z))
        radii.append(RADII[element])
    params = freesasa.Parameters({"probe-radius": probe,
                                  "algorithm": freesasa.LeeRichards,
                                  "n-slices": 100})
    result = freesasa.calcCoord(coords, radii, params)
    return [result.atomArea(i) for i in range(result.nAtoms())]


def burial(record, pep_chain, mhc_chains, position, probe, shared_only):
    st = gemmi.read_structure(str(STRUCT_DIR / f"{record}.cif"))
    st.setup_entities()
    st.remove_alternative_conformations()
    model = st[0]

    chains = {ch.name: ch for ch in model}
    for name in [pep_chain] + mhc_chains:
        if name not in chains:
            sys.exit(f"ERROR: {record} has no chain {name}. Chains: {sorted(chains)}")

    peptide = polymer_residues(chains[pep_chain])
    if not 1 <= position <= len(peptide):
        sys.exit(f"ERROR: {record} peptide has {len(peptide)} residues, "
                 f"no position {position}")
    target = peptide[position - 1]

    keep = SHARED_SER_SEP if shared_only else None
    target_atoms = atoms_of([target], keep)
    if not target_atoms:
        sys.exit(f"ERROR: {record} position {position} ({target.name}) contributed no "
                 f"atoms. shared_only={shared_only}")

    # This guard is OUTSIDE `if shared_only`. It used to be inside it, which made
    # --all-atom the unguarded path: a register shift that the shared-atom column
    # refused would be scored and reported without complaint under --all-atom.
    # The identity of the residue being measured is not a property of which atom
    # column is being printed.
    present = {a.name for a in target if a.altloc in ("", "A", "\0")}
    missing = SHARED_SER_SEP - present
    if missing:
        sys.exit(f"ERROR: {record} position {position} ({target.name}) is missing "
                 f"shared atoms {sorted(missing)}. Either this is not the residue "
                 f"you think it is -- check MODIFIED for a non-standard residue "
                 f"being dropped from the peptide and shifting the register -- or "
                 f"the position is genuinely not SER/SEP-like. Refusing either way.")

    # The target residue's atoms must come first in both calculations so the same
    # indices address them. Order within the residue is identical in both calls.
    others_peptide = atoms_of([r for r in peptide if r is not target])
    others_mhc = []
    for name in mhc_chains:
        others_mhc.extend(atoms_of(polymer_residues(chains[name])))

    n = len(target_atoms)
    alone = sasa_per_atom(target_atoms + others_peptide, probe)[:n]
    complexed = sasa_per_atom(target_atoms + others_peptide + others_mhc, probe)[:n]

    sasa_alone, sasa_complex = sum(alone), sum(complexed)
    if sasa_alone <= 0.0:
        sys.exit(f"ERROR: {record} position {position} has zero reference SASA; "
                 f"burial is undefined.")

    return {
        "record": record,
        "resname": target.name,
        "seqid": target.seqid.num,
        "n_atoms": n,
        "pep_len": len(peptide),
        "sasa_alone": sasa_alone,
        "sasa_complex": sasa_complex,
        "burial": 1.0 - sasa_complex / sasa_alone,
    }


def disorder(record, pep_chain, position):
    """B-factor of the measured side chain, relative to the whole structure.

    Burial is a statement about where atoms ARE. It is only as good as how well
    those atoms were determined. Across the eleven records here,
    Spearman(P6 burial, side-chain B / structure mean B) = -0.64: the less
    buried a P6 is, the more mobile its side chain. The two extremes that carry
    the headline are the two extremes of this column -- 7CIR's buried serine
    sits at 1.01x the structure mean while 7DYN's exposed phosphoserine sits at
    2.71x. That does not refute "phosphorylation evicts P6", since a phosphate
    projecting into solvent SHOULD be mobile, but it does mean the exposed
    numbers describe poorly determined atoms and must never be quoted to three
    decimals as if they were positions.
    """
    st = gemmi.read_structure(str(STRUCT_DIR / f"{record}.cif"))
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    model = st[0]
    allb = [a.b_iso for ch in model for r in ch for a in r]
    ch = next((c for c in model if c.name == pep_chain), None)
    if ch is None or not allb:
        return None
    res = [r for r in ch if any(a.name == "CA" for a in r)]
    if len(res) < position:
        return None
    target = res[position - 1]
    sc = [a.b_iso for a in target if a.name not in ("N", "CA", "C", "O")]
    if not sc:
        return None
    mean_all = sum(allb) / len(allb)
    return (sum(sc) / len(sc)) / mean_all if mean_all else None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--records",
                    help="comma-separated PDB ids, or a family name: "
                         + ", ".join(FAMILIES) + ". Default: the zhao family. "
                         "Chains are assumed C/A/B, which holds for both "
                         "families; a record with a different layout must be "
                         "added to RECORDS explicitly.")
    ap.add_argument("--position", type=int, default=6,
                    help="peptide position, 1-based from the N terminus (default 6)")
    ap.add_argument("--probe", type=float, default=1.4,
                    help="freesasa probe radius in Angstrom (default 1.4)")
    ap.add_argument("--no-b2m", action="store_true",
                    help="occlusion by the heavy chain only, beta-2 microglobulin "
                         "excluded from the complex")
    ap.add_argument("--all-atom", action="store_true",
                    help="report the all-atom column as the headline instead of the "
                         "shared-atom column. Inflated for phosphorylated residues; "
                         "see the module docstring.")
    ap.add_argument("--all-positions", action="store_true",
                    help="every peptide position rather than one")
    args = ap.parse_args()

    if args.records:
        ids = FAMILIES.get(args.records.lower()) or [
            r.strip().lower() for r in args.records.split(",") if r.strip()]
    else:
        ids = FAMILIES["zhao"]
    # Resolve the AUTH chain ids from data/chain_selection.json rather than
    # assuming C/A/B. In the EPR family four of the seven records put the
    # peptide on auth chain E (7RZJ, 7S79, 7S7D, 7S8E), so the C assumption
    # silently dropped them with "has no chain C".
    by_id = {r[0]: r for r in RECORDS}
    sel_path = pathlib.Path(__file__).resolve().parents[1] / "data" / "chain_selection.json"
    sel = {}
    if sel_path.exists():
        import json as _json
        sel = {k.lower(): v for k, v in _json.loads(sel_path.read_text()).items()}

    def resolve(rid):
        if rid in by_id:
            return by_id[rid]
        entry = sel.get(rid.lower())
        if not entry:
            return (rid, "C", "A", "B")
        want = {"PEPTIDE": None, "MHC_I_HEAVY": None, "B2M": None}
        for ch in entry.get("chains", []):
            role = ch.get("role")
            if role in want and want[role] is None:
                auth = ch.get("rcsb_auth_asym_ids") or []
                want[role] = auth[0] if auth else ch.get("auth_guess")
        return (rid, want["PEPTIDE"] or "C",
                     want["MHC_I_HEAVY"] or "A",
                     want["B2M"] or "B")

    records = [resolve(i) for i in ids]

    shared_only = not args.all_atom
    positions = range(1, 11) if args.all_positions else [args.position]

    print(f"probe radius {args.probe} A, "
          f"{'heavy chain only' if args.no_b2m else 'heavy chain + b2m'}, "
          f"{'shared-atom (SER/SEP common atoms)' if shared_only else 'ALL-ATOM'}")
    print()

    for position in positions:
        rows = []
        for record, pep, heavy, b2m in records:
            mhc = [heavy] if args.no_b2m else [heavy, b2m]
            try:
                row = burial(record, pep, mhc, position, args.probe, shared_only)
                # Burial says where atoms are; this says how well they were
                # determined. Never report one without the other.
                try:
                    row["bratio"] = disorder(record, pep, position)
                except Exception:
                    row["bratio"] = None
                rows.append(row)
            except SystemExit as exc:
                print(f"  {record}: {exc}")
        if not rows:
            continue

        print(f"position P{position}")
        print(f"  {'record':8s} {'res':5s} {'n':>3s} {'len':>4s} "
              f"{'alone':>8s} {'complex':>8s} {'burial':>7s} {'B/meanB':>8s}")
        for r in rows:
            br = r.get("bratio")
            brs = f"{br:8.2f}" if br is not None else f"{'-':>8s}"
            flag = "  <- poorly determined" if (br is not None and br >= 2.0) else ""
            print(f"  {r['record']:8s} {r['resname']:5s} {r['n_atoms']:3d} "
                  f"{r['pep_len']:4d} {r['sasa_alone']:8.2f} "
                  f"{r['sasa_complex']:8.2f} {r['burial']:7.3f} {brs}{flag}")

        lens = {r["pep_len"] for r in rows}
        if len(lens) > 1:
            print(f"  NOTE: peptide lengths differ ({sorted(lens)}). Position "
                  f"P{position} is a sequence-position match, not a verified "
                  f"structural register match.")
        print("  NOTE: the denominator SASA(peptide alone) is conformation-dependent "
              "and is not constant across these records; see the column.")
        print("  NOTE: B/meanB is the measured side chain's mean B-factor over the "
              "structure's. Across these records Spearman(burial, B/meanB) = -0.64, "
              "so the least buried side chains are also the least well determined. "
              "A burial figure with B/meanB >= 2 is not a position; do not quote it "
              "to three decimals.")
        print()


if __name__ == "__main__":
    main()
