#!/usr/bin/env python3
"""Chemical validity of a predicted peptide backbone, as a committed script.

WHY THIS EXISTS. The most categorical result in this project -- 3/3/8
out-of-range peptide bonds in the phospho arms against 0 in all four
non-phospho arms, a spurious terminal OXT on an internal residue in 5/5
samples, worst clash 0.40 A -- was computed once, ad hoc, and never committed.
A central table resting on an uncommitted calculation is the same failure class
as the patch file that silently reverted every fix: the number exists, nothing
reproduces it. Found by audit 2026-12-10.

WHAT IT MEASURES, on output coordinates only. No truth, no deposit, no model.
Each is a fact about chemistry, not a comparison to an answer:

  * peptide bond C(i)-N(i+1). Ideal 1.329 A; anything outside [1.20, 1.50] is
    not a peptide bond. This is the headline violation.
  * internal OXT. OXT is the terminal carboxyl oxygen. On any residue except
    the last it is chemically impossible, and its presence means a free-amino-acid
    reference conformer was emitted without pruning the leaving atoms.
  * CA-CA(i+1) distance. 3.80 A trans, ~2.9 A cis. Outside [2.7, 4.1] the chain
    is broken regardless of what the C-N says.
  * N-CA and CA-C, the intra-residue backbone bonds. Ideal 1.458 and 1.525.
  * heavy-atom clashes below a van der Waals floor, excluding bonded neighbours.
  * the PHOSPHATE GROUP's own geometry on SEP/TPO/PTR -- the ester P-O, the three
    terminal P-O, and every O-P-O angle. Added 2026-12-11 after Soultana et al.
    (bioRxiv 10.64898/2026.11.30.770179) reported Boltz-2 distorting the
    phosphate at 60 of 93 sites, and steering potentials making it worse. A
    restrained run can reach the right POSITION with a broken phosphate, and
    nothing here would previously have said so.

THE CONTROL THAT DECIDES EVERYTHING. If standard residues violate at a
comparable rate, these models are simply loose about backbone geometry and the
missing-frame mechanism explains nothing. Run --baseline over arms that contain
no modified residue before quoting any violation count. The local evidence says
that baseline is 0, but that is one scaffold and one checkpoint.
"""
from __future__ import annotations

import argparse
import collections
import math
import pathlib
import sys

# Accepted ranges. Stated here rather than imported so the numbers this script
# prints do not depend on a library's idea of ideal geometry.
PEPTIDE_BOND = (1.20, 1.50)      # C(i)-N(i+1), ideal 1.329
CA_CA = (2.70, 4.10)             # ideal 3.80 trans
N_CA = (1.30, 1.60)              # ideal 1.458
CA_C = (1.40, 1.70)              # ideal 1.525
CLASH = 2.20                     # heavy-atom floor, excluding bonded pairs
BACKBONE = ("N", "CA", "C", "O")

# PHOSPHATE GROUP, added 2026-12-11. Soultana et al. (bioRxiv
# 10.64898/2026.11.30.770179, 2026-12-01) benchmarked four co-folding models on
# 93 phosphosites and found Boltz-2 emitted a DISTORTED phosphate group at 60 of
# them -- and that steering potentials made distortion WORSE. This script
# already catches a mangled backbone but said nothing about the phosphate
# itself, so a restrained run that drags P6 into the crystal pose could have
# been reported as a success while carrying a broken phosphate. That is the
# specific way "we got the structure by any means" can be false while every
# number looks fine.
#
# Ideal phosphoserine geometry: the ester P-OG is long (~1.60 A), the three
# terminal P-O are short (~1.50 A, formally between single and double bond), and
# all six O-P-O angles are near tetrahedral. Ranges are deliberately generous --
# the point is to catch distortion, not to grade refinement.
P_OG = (1.45, 1.78)              # ester bond to the side-chain oxygen, ideal ~1.60
P_OT = (1.38, 1.68)              # P to a terminal oxygen, ideal ~1.50
OPO = (98.0, 122.0)              # any O-P-O angle, ideal ~109.5
PHOSPHO_RES = {                  # residue -> (ester oxygen, terminal oxygens)
    "SEP": ("OG", ("O1P", "O2P", "O3P")),
    "TPO": ("OG1", ("O1P", "O2P", "O3P")),
    "PTR": ("OH", ("O1P", "O2P", "O3P")),
}


def read_pdb(path: pathlib.Path, chain: str):
    """chain -> ordered list of (resnum, resname, {atom: (x,y,z)})."""
    res: dict[int, tuple[str, dict]] = {}
    order: list[int] = []
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[21] != chain:
            continue
        alt = line[16]
        if alt not in (" ", "A"):
            continue
        name = line[12:16].strip()
        resn = line[17:20].strip()
        try:
            num = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        if num not in res:
            res[num] = (resn, {})
            order.append(num)
        res[num][1][name] = xyz
    return [(n, res[n][0], res[n][1]) for n in order]


def split_cif_row(row: str) -> list[str]:
    """Split one mmCIF loop row, respecting single and double quotes."""
    out, cur, quote = [], [], None
    for ch in row:
        if quote:
            if ch == quote:
                quote = None
            else:
                cur.append(ch)
        elif ch in "'\"":
            quote = ch
        elif ch.isspace():
            if cur:
                out.append("".join(cur))
                cur = []
        else:
            cur.append(ch)
    if cur:
        out.append("".join(cur))
    return out


def read_cif_chains(path: pathlib.Path):
    """chain id -> ordered list of (resnum, resname, {atom: (x,y,z)}), from mmCIF.

    The structure dump writes mmCIF, not PDB, which is why the PDB-only reader
    above never ran against a real dump and why this script's table was never
    committed (found 2026-12-10). Parses the _atom_site loop by column name
    rather than by position, because the dump's column order is gemmi's and not
    guaranteed stable across versions.
    """
    text = path.read_text().splitlines()
    cols: dict[str, int] = {}
    rows: list[str] = []
    in_loop = False
    for line in text:
        s = line.strip()
        if s.startswith("_atom_site."):
            cols[s.split(".", 1)[1]] = len(cols)
            in_loop = True
            continue
        if in_loop:
            if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
                break
            rows.append(s)
    need = ("label_atom_id", "label_comp_id", "Cartn_x", "Cartn_y", "Cartn_z")
    if not cols or any(c not in cols for c in need):
        return {}
    ch_key = "auth_asym_id" if "auth_asym_id" in cols else "label_asym_id"
    seq_key = "auth_seq_id" if "auth_seq_id" in cols else "label_seq_id"
    alt_key = cols.get("label_alt_id")
    model_key = cols.get("pdbx_PDB_model_num")

    chains: dict[str, dict] = {}
    order: dict[str, list] = {}
    # Residue identity is tracked by the (comp_id, raw seq id) pair as it
    # appears, NOT by a per-row counter. An earlier version incremented a
    # counter on every ATOM row whose label_seq_id was '.', which fabricated
    # one pseudo-residue per atom and, worse, could collide with a real
    # residue number further down the chain and silently swallow that
    # residue's atoms into the pseudo-residue. That is exactly the modified
    # residue case the fallback was written to protect.
    prev_key: dict[str, tuple] = {}
    synth: dict[str, int] = {}
    model_seen = None
    bad_rows = 0

    # mmCIF loop VALUES MAY CONTINUE ON THE NEXT LINE. Upstream's writer
    # wraps long atom records: in one truth.cif the field-count histogram is
    # {19: 2410, 18: 662, 1: 662, 17: 108, 2: 108} -- every short line is
    # paired with a continuation carrying exactly the missing fields. So a row
    # is assembled by consuming tokens until the header's width is reached,
    # not by assuming one line is one row.
    #
    # Getting this wrong is costly and quiet. Treating each line as a row and
    # skipping the short ones (`len(f) < len(cols): continue`) silently dropped
    # 770 of 3,180 atoms, 24%, all side chains -- so an audit over these files
    # ran on three quarters of the structure with nothing to say so. Treating
    # a short line as malformed instead is just as wrong in the other
    # direction. I first read this as an upstream writer defect; it is not,
    # it is legal mmCIF that the reader has to honour.
    width = len(cols)
    records: list[list[str]] = []
    buf: list[str] = []
    overlong = 0
    for row in rows:
        buf.extend(split_cif_row(row))
        while len(buf) >= width:
            records.append(buf[:width])
            buf = buf[width:]
    if buf:
        # A trailing partial record cannot be completed; count it rather than
        # pad it, because padding would invent coordinates.
        overlong += 1
    bad_rows = overlong

    for f in records:
        if alt_key is not None and f[alt_key] not in (".", "?", "A"):
            continue
        if model_key is not None and model_key < len(f):
            # Keep one model. Without this, a multi-model file mixes
            # coordinates from different models inside a single residue,
            # because later rows overwrite earlier ones per atom name.
            if model_seen is None:
                model_seen = f[model_key]
            elif f[model_key] != model_seen:
                continue
        ch = f[cols[ch_key]].strip("'\"")
        resn = f[cols["label_comp_id"]].strip("'\"")
        name = f[cols["label_atom_id"]].strip("'\"")
        raw = f[cols[seq_key]].strip("'\"")

        d = chains.setdefault(ch, {})
        o = order.setdefault(ch, [])
        key = (resn, raw)
        try:
            num = int(raw)
        except ValueError:
            if prev_key.get(ch) == key:
                num = synth[ch]
            else:
                base = (o[-1] if o else 0)
                num = base + 1
                while num in d:
                    num += 1
                synth[ch] = num
        prev_key[ch] = key

        try:
            xyz = (float(f[cols["Cartn_x"]]), float(f[cols["Cartn_y"]]),
                   float(f[cols["Cartn_z"]]))
        except ValueError:
            continue
        if num not in d:
            d[num] = (resn, {})
            o.append(num)
        d[num][1][name] = xyz

    if bad_rows:
        print(f"  !! {path.name}: {bad_rows} trailing field(s) left over after "
              f"assembling {len(records)} atom records -- file is truncated")
    return {ch: [(n, d[n][0], d[n][1]) for n in order[ch]] for ch, d in chains.items()}


def peptide_chain(chains):
    """The shortest polymer chain: the peptide.

    Hard-coding chain 'C' was a PDB-era assumption; the dump labels chains A1/A2/A3
    and their order is the tokenizer's, not the deposit's. Picking the shortest
    chain is right for every record here (9-10mer peptide vs 100 and 275 residue
    MHC chains) and fails loudly rather than silently auditing the wrong chain.
    """
    cands = [(len(v), k) for k, v in chains.items() if len(v) >= 2]
    if not cands:
        return None, None
    n, k = min(cands)
    return k, chains[k]


def dist(a, b) -> float:
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))


def angle(a, b, c) -> float:
    """Angle a-b-c in degrees, b the vertex. Returns nan on a degenerate pair
    rather than raising, so one bad atom cannot abort a whole arm."""
    u = [p - q for p, q in zip(a, b)]
    v = [p - q for p, q in zip(c, b)]
    nu = math.sqrt(sum(x * x for x in u))
    nv = math.sqrt(sum(x * x for x in v))
    if nu == 0.0 or nv == 0.0:
        return float("nan")
    cos = sum(x * y for x, y in zip(u, v)) / (nu * nv)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def audit(residues) -> dict:
    out = collections.defaultdict(list)
    n = len(residues)
    for i, (num, resn, at) in enumerate(residues):
        last = i == n - 1
        if "OXT" in at and not last:
            out["internal_OXT"].append(f"{resn}{num}")
        # Phosphate group internal geometry. Reported as its own keys so a
        # distorted phosphate can never be absorbed into a backbone count.
        if resn in PHOSPHO_RES:
            est, terms = PHOSPHO_RES[resn]
            tag = f"{resn}{num}"
            if "P" not in at:
                out["phos_missing_P"].append(tag)
            else:
                present = [t for t in terms if t in at]
                if len(present) < 3:
                    out["phos_missing_O"].append(
                        f"{tag} has {len(present)}/3 terminal O")
                if est in at:
                    d = dist(at["P"], at[est])
                    if not P_OG[0] <= d <= P_OG[1]:
                        out["phos_P_O_ester"].append(f"{tag} P-{est} {d:.3f}")
                else:
                    out["phos_missing_O"].append(f"{tag} no ester {est}")
                for t in present:
                    d = dist(at["P"], at[t])
                    if not P_OT[0] <= d <= P_OT[1]:
                        out["phos_P_O_term"].append(f"{tag} P-{t} {d:.3f}")
                # All O-P-O angles, ester oxygen included.
                oxy = ([est] if est in at else []) + present
                for a_i in range(len(oxy)):
                    for b_i in range(a_i + 1, len(oxy)):
                        th = angle(at[oxy[a_i]], at["P"], at[oxy[b_i]])
                        if th != th:      # nan
                            continue
                        if not OPO[0] <= th <= OPO[1]:
                            out["phos_OPO_angle"].append(
                                f"{tag} {oxy[a_i]}-P-{oxy[b_i]} {th:.1f}")
        for nm, (lo, hi) in (("N_CA", N_CA), ("CA_C", CA_C)):
            pair = ("N", "CA") if nm == "N_CA" else ("CA", "C")
            if pair[0] in at and pair[1] in at:
                d = dist(at[pair[0]], at[pair[1]])
                if not lo <= d <= hi:
                    out[nm].append(f"{resn}{num} {d:.3f}")
        if not last:
            nxt_num, nxt_resn, nxt = residues[i + 1]
            # Consecutive entries in the list are only BONDED if consecutive in
            # numbering. A crystal with an unresolved residue (7sih truth is
            # missing residue 6) leaves a gap, and measuring 5->7 reports a
            # 3.84 A "peptide bond" that is really a chain break the deposit
            # declares. Counting those put a violation on the crystal itself,
            # which is the floor these thresholds are calibrated against.
            if nxt_num != num + 1:
                out["chain_gap"].append(f"{resn}{num}/{nxt_resn}{nxt_num}")
                continue
            if "C" in at and "N" in nxt:
                d = dist(at["C"], nxt["N"])
                if not PEPTIDE_BOND[0] <= d <= PEPTIDE_BOND[1]:
                    out["peptide_bond"].append(
                        f"{resn}{num}-{nxt_resn}{nxt_num} {d:.3f}")
            if "CA" in at and "CA" in nxt:
                d = dist(at["CA"], nxt["CA"])
                if not CA_CA[0] <= d <= CA_CA[1]:
                    out["CA_CA"].append(
                        f"{resn}{num}-{nxt_resn}{nxt_num} {d:.3f}")

    # clashes, skipping atoms in the same or adjacent residues, which are bonded
    # Exclusion is by residue NUMBER, not list position. With list position,
    # a numbering gap (an unresolved residue) made 5 and 7 look like bonded
    # neighbours, so every atom pair across exactly that gap was skipped --
    # hiding steric overlap at the one place the adjacency fix was written for.
    flat = []
    for i, (num, resn, at) in enumerate(residues):
        for nm, xyz in at.items():
            if not nm.startswith("H"):
                flat.append((num, f"{resn}{num}:{nm}", xyz))
    worst = None
    for a in range(len(flat)):
        for b in range(a + 1, len(flat)):
            if abs(flat[a][0] - flat[b][0]) <= 1:
                continue
            d = dist(flat[a][2], flat[b][2])
            if d < CLASH:
                out["clash"].append(f"{flat[a][1]}/{flat[b][1]} {d:.3f}")
                if worst is None or d < worst:
                    worst = d
    if worst is not None:
        out["_worst_clash"] = [f"{worst:.3f}"]
    return dict(out)


def classify(residues, std):
    """('phospho'|'nonstandard'|'standard', sorted non-standard residue names)."""
    ns = sorted({r for _, r, _ in residues if r not in std})
    if not ns:
        return "standard", ns
    if any(r in ("SEP", "TPO", "PTR") for r in ns):
        return "phospho", ns
    return "nonstandard", ns


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Chemical validity of predicted peptide backbones. "
                    "Truth-free: reads output coordinates only.")
    ap.add_argument("roots", nargs="+",
                    help="run directories; each is reported as an arm. A "
                         "directory containing 'structures/<id>/sample*.cif' is "
                         "walked automatically.")
    ap.add_argument("--chain", default=None,
                    help="peptide chain id. Default: the shortest chain in each "
                         "file, which is correct for these dumps and does not "
                         "depend on the tokenizer's chain labelling.")
    ap.add_argument("--crystal", action="store_true",
                    help="also audit truth.cif. The deposited crystal is the "
                         "floor: if it fails these tests the thresholds are "
                         "wrong, not the model.")
    a = ap.parse_args()

    STD = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS",
           "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP",
           "TYR", "VAL"}
    # chain_gap is reported so a missing residue is visible as itself rather
    # than inflating the bond and CA-CA counts (see audit() for why).
    KEYS = ("peptide_bond", "internal_OXT", "CA_CA", "N_CA", "CA_C", "clash",
            "chain_gap",
            # Phosphate group, 2026-12-11. These are only ever non-zero on an
            # arm that CONTAINS a phosphorylated residue, so a zero here on an
            # unmodified arm is not evidence of anything -- read them alongside
            # the arm's chemistry.
            "phos_P_O_ester", "phos_P_O_term", "phos_OPO_angle",
            "phos_missing_P", "phos_missing_O")

    # (arm, class) -> stats. Classifying per FILE, not per arm, is the whole
    # point: the 21-record arms mix phosphorylated and unmodified peptides, so an
    # arm-level split makes every arm "modified" and destroys the control. Per
    # file, the comparison is within one arm -- same checkpoint, same scaffold
    # family, same sampling -- which is a far stronger control than comparing
    # across arms that also differ by checkpoint.
    missing_chain: list[str] = []
    cells: dict[tuple, dict] = {}
    seen_ns: dict[tuple, set] = {}
    examples: dict[tuple, list] = {}

    for root in a.roots:
        d = pathlib.Path(root)
        # The arm LABEL must distinguish runs that share a basename. Passing
        # runs/chem_typing_{off,treatment,sham}/pre/sep4 would otherwise give
        # three arms all called "sep4", and the cells dict would silently merge
        # them into one -- turning the typing comparison into a pool of 60
        # samples of nothing. Prefer the typing mode recorded in the run's own
        # PROVENANCE.json, which is why that stamp carries it.
        arm = d.name
        prov = d / "PROVENANCE.json"
        if prov.is_file():
            try:
                import json
                typing = json.loads(prov.read_text()).get("parent_typing")
                if typing:
                    arm = f"{typing}/{d.name}"
            except Exception:
                pass
        if arm == d.name and d.parent.name not in ("", "/"):
            # No stamp: fall back to the parent directory, which is where the
            # checkpoint or run tag lives.
            arm = f"{d.parent.name}/{d.name}"
        files = sorted(d.rglob("sample*.cif"))
        if a.crystal:
            files += sorted(d.rglob("truth.cif"))
        if not files:
            files = sorted(d.rglob("*.pdb"))
        if not files:
            print(f"  !! {root}: no sample*.cif or *.pdb found")
            continue
        for f in files:
            if f.suffix == ".cif":
                chains = read_cif_chains(f)
                if a.chain:
                    residues = chains.get(a.chain)
                    ch = a.chain
                else:
                    ch, residues = peptide_chain(chains)
            else:
                residues = read_pdb(f, a.chain or "C")
                ch = a.chain or "C"
            if not residues:
                # Never silently drop a file: a reduced `files` count in the
                # table reads as a real denominator.
                missing_chain.append(f"{f}")
                continue
            cls, ns = classify(residues, STD)
            if f.name == "truth.cif":
                cls = "crystal/" + cls
            key = (arm, cls)
            c = cells.setdefault(key, collections.Counter())
            seen_ns.setdefault(key, set()).update(ns)
            r = audit(residues)
            c["files"] += 1
            for k in KEYS:
                if r.get(k):
                    c[k] += len(r[k])
                    c[k + "_files"] += 1
            if r.get("_worst_clash"):
                w = float(r["_worst_clash"][0])
                if "worst" not in c or w < c["worst"]:
                    c["worst"] = w
            if r.get("peptide_bond") and len(examples.setdefault(key, [])) < 3:
                examples[key].append(f"{f.parent.name}/{f.stem}: "
                                     + "; ".join(r["peptide_bond"][:2]))

    chain_desc = (f"chain {a.chain}" if a.chain else "shortest chain")
    print(f"\npeptide = {chain_desc} · peptide bond accepted "
          f"{PEPTIDE_BOND[0]}-{PEPTIDE_BOND[1]} A (ideal 1.329) · "
          f"clash floor {CLASH} A")
    print("cell = violating files / files in that cell\n")
    hdr = f"{'arm':<22}{'class':<16}{'files':>6}"
    # Full key names, abbreviated only where unambiguous. k.split("_")[0]
    # rendered both CA_CA and CA_C as "CA" and N_CA as "N", so a reader could
    # not tell which bond a column counted -- and the 20/20 column was read as
    # N-CA when it is CA-C. A column nobody can name is worse than no column.
    SHORT = {"peptide_bond": "C-N", "internal_OXT": "OXT", "CA_CA": "CA-CA",
             "N_CA": "N-CA", "CA_C": "CA-C", "clash": "clash",
             "chain_gap": "gap"}
    hdr += "".join(f"{SHORT.get(k, k):>9}" for k in KEYS)
    print(hdr + f"{'worst':>8}  non-standard")
    print("-" * (len(hdr) + 28))
    for (arm, cls) in sorted(cells):
        c = cells[(arm, cls)]
        nfiles = c["files"]
        row = f"{arm:<22}{cls:<16}{nfiles:>6}"
        for k in KEYS:
            nf = c.get(k + "_files", 0)
            cell = "{}/{}".format(nf, nfiles) if nf else "0"
            row += "{:>9}".format(cell)
        worst = "{:.2f}".format(c["worst"]) if "worst" in c else "--"
        row += "{:>8}".format(worst)
        row += "  " + (",".join(sorted(seen_ns[(arm, cls)])) or "-- all standard")
        print(row)

    # Pooled control.
    def pool(pred):
        agg = collections.Counter()
        for (arm, cls), c in cells.items():
            if pred(cls):
                for k, v in c.items():
                    if k == "worst":
                        continue
                    agg[k] += v
        return agg

    pho = pool(lambda c: c == "phospho")
    stdp = pool(lambda c: c == "standard")
    cry = pool(lambda c: c.startswith("crystal/"))

    print("\n" + "=" * 78)
    print(" THE CONTROL -- phosphorylated vs unmodified peptides, same arms")
    print("=" * 78)
    for key in ("peptide_bond", "internal_OXT", "clash", "CA_CA"):
        line = f"  {key:<14}"
        for label, agg in (("phospho", pho), ("unmodified", stdp),
                           ("crystal", cry)):
            n = agg.get("files", 0)
            if not n:
                continue
            f_ = agg.get(key + "_files", 0)
            line += f"  {label} {f_}/{n} ({f_/n:5.1%})"
        print(line)
    print("\n If the two prediction columns are comparable, these models are")
    print(" simply loose about backbone geometry and the residue-identity")
    print(" mechanism explains nothing.")

    if missing_chain:
        print(f"\n!! {len(missing_chain)} file(s) had no peptide chain and are "
              f"NOT counted in any row above:")
        for m in missing_chain[:5]:
            print(f"   {m}")
        print("   a row's `files` count is therefore not the number of "
              "structures on disk; fix --chain before using this table")

    if examples:
        print("\n out-of-range peptide bonds, first few:")
        for key in sorted(examples):
            for e in examples[key]:
                print(f"   [{key[0]}/{key[1]}] {e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
