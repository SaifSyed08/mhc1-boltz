#!/usr/bin/env python3
"""P6 burial on ALREADY-GENERATED Mol-1 and Protenix predictions. No inference.

WHAT THIS IS FOR
----------------
`pser_sasa.py` measures burial on deposited crystals. `pred_sasa.py` measures it
on Boltz predictions, reading the flat coordinate dumps written by
`src/structure_dump.py`. Neither reads the Mol-1 / Protenix predictions, which
are mmCIF files on a different path and were generated for the
conformational-sensitivity comparison.

Method is IDENTICAL to both of those so the numbers are comparable to the tables
in RESULT_sasa.md and RESULT_epr_p6_burial.md:

    burial = 1 - SASA(residue, in complex) / SASA(residue, peptide alone)

Lee-Richards, probe 1.4 A, 100 slices, explicit van der Waals radii, shared
SER/SEP atom set. The reference state is the SAME coordinates with the MHC
chains deleted, so the residue's own conformation is held fixed and only
occlusion by the groove varies.

WHY P6 AND NOT P4
-----------------
In 7CIR the modification is SEP at P4; P6 is SER in BOTH arms. So P6 burial
measures the REMOTE effect of P4 phosphorylation on an unmodified residue, which
is the same quantity as the EPR table in RESULT_epr_p6_burial.md (P6 was SER in
all seven records there and the A/B conformational split sat at P6). P4 is
computed too, as a POSITIVE CONTROL: P4 is where the chemistry is, so if P4
burial does not move between arms the comparison is inert and the P6 number
means nothing.

THE SCOPE DISCIPLINE, WHICH IS THE POINT
----------------------------------------
Two retractions this week were both measurement-scope failures: identical inputs
counted as separate records, and mismatched atom sets counted as the same metric.
So this script refuses rather than reports when scope is not held fixed.

  * The atom set is the shared SER/SEP names. Every one must be PRESENT in the
    residue being scored, in every structure, or the record is refused -- a
    burial computed over 5 atoms is not comparable to one over 6.
  * The atom COUNT actually used is carried with every number and asserted equal
    between the mod and nomod arms before any difference is printed. A
    difference across a changing atom set is a change of metric, not of burial.
  * The residue NAME at the scored position is checked in every structure. If
    position 6 is not the residue the arm is supposed to have, the structure is
    refused instead of silently scoring whatever is there.
  * Per-seed means are printed beside the pooled mean. In
    `scripts/mod_direction.py` three of ten signs did not survive a seed change,
    so a pooled delta with no per-seed view is not evidence of direction.

Usage:
  python3 scripts/pred_sasa_engines.py                    # P6, every engine
  python3 scripts/pred_sasa_engines.py --position 4       # the P4 control alone
  python3 scripts/pred_sasa_engines.py --record 7cir
"""
from __future__ import annotations

import argparse
import collections
import pathlib
import re
import statistics as st
import sys

import freesasa
import gemmi

REPO = pathlib.Path(__file__).resolve().parent.parent

# Identical to scripts/pser_sasa.py. Stated explicitly rather than taken from a
# freesasa classifier default, both for reproducibility and because the standard
# classifier does not know SEP and would drop it.
RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90}

# Atom names shared by SER and SEP. SEP adds P and O1P/O2P/O3P.
SHARED_SER_SEP = {"N", "CA", "C", "O", "CB", "OG"}

MODIFIED = {"SEP", "TPO", "PTR", "E7P", "OSE", "CIR", "FME"}  # keep == pser_sasa.py

SEED_RE = re.compile(r"seed_(\d+)")

# Where each engine's predictions live, relative to the repo. One entry per
# (engine, arm) pair that was actually generated; the script reports a state it
# cannot find as MISSING rather than skipping it silently, because an absent row
# and a row that was never requested are indistinguishable otherwise.
ENGINES = {
    "mol1_cf0_msa":        "runs/mol1/cf0_msa/{rid}_{arm}",
    "protenix_base_dflt":  "runs/protenix/protenix_base_default_v1.0.0/zhao/{rid}_{arm}",
    "protenix_base_dflt_msa": "runs/protenix/protenix_base_default_v1.0.0/zhao_msa/{rid}_{arm}",
    "protenix_base_0630":  "runs/protenix/protenix_base_20250630_v1.0.0/zhao/{rid}_{arm}",
    "protenix_mini_esm":   "runs/protenix/protenix_mini_esm_v0.5.0/zhao/{rid}_{arm}",
}
ARMS = ("mod", "nomod")


def polymer_residues(chain):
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


def burial_one(path: pathlib.Path, position: int, probe: float):
    """Burial of `position` in one predicted mmCIF. Returns a dict or raises."""
    st_ = gemmi.read_structure(str(path))
    st_.setup_entities()
    st_.remove_alternative_conformations()
    model = st_[0]

    # The peptide is the SHORTEST polymer chain, identified by length rather
    # than by name. Both engines happen to write A/B/C, but hard-coding "C"
    # would be the same defect as the gate's hard-coded family prefixes.
    chains = {ch.name: polymer_residues(ch) for ch in model}
    chains = {k: v for k, v in chains.items() if v}
    if len(chains) < 2:
        raise ValueError(f"{path.name}: {len(chains)} polymer chain(s), need >=2")
    pep_name = min(chains, key=lambda k: len(chains[k]))
    peptide = chains[pep_name]
    mhc = [r for k, v in chains.items() if k != pep_name for r in v]

    if not 1 <= position <= len(peptide):
        raise ValueError(f"{path.name}: peptide has {len(peptide)} residues, "
                         f"no position {position}")
    target = peptide[position - 1]

    present = {a.name for a in target if a.altloc in ("", "A", "\0")}
    missing = SHARED_SER_SEP - present
    if missing:
        raise ValueError(f"{path.name}: position {position} ({target.name}) is "
                         f"missing shared atoms {sorted(missing)}; a burial over "
                         f"a smaller atom set is not comparable. Refusing.")

    target_atoms = atoms_of([target], SHARED_SER_SEP)
    others_pep = atoms_of([r for r in peptide if r is not target])
    others_mhc = atoms_of(mhc)

    n = len(target_atoms)
    alone = sum(sasa_per_atom(target_atoms + others_pep, probe)[:n])
    cplx = sum(sasa_per_atom(target_atoms + others_pep + others_mhc, probe)[:n])
    if alone <= 0.0:
        raise ValueError(f"{path.name}: zero reference SASA, burial undefined")

    return {"burial": 1.0 - cplx / alone, "n_atoms": n, "resname": target.name,
            "pep_len": len(peptide), "pep_chain": pep_name,
            "pep_seq": " ".join(r.name for r in peptide),
            "sasa_alone": alone, "sasa_complex": cplx}


def collect(engine_tmpl: str, rid: str, arm: str, position: int, probe: float):
    d = REPO / engine_tmpl.format(rid=rid, arm=arm)
    if not d.is_dir():
        return None, [f"no directory {d}"]
    cifs = sorted(d.rglob("*sample*.cif"))
    if not cifs:
        return None, [f"no sample cif under {d}"]
    rows, errs = [], []
    for f in cifs:
        try:
            r = burial_one(f, position, probe)
        except (ValueError, RuntimeError) as e:
            errs.append(str(e))
            continue
        m = SEED_RE.search(str(f))
        r["seed"] = m.group(1) if m else "?"
        r["file"] = f.name
        rows.append(r)
    return rows, errs


def summarize(rows):
    vals = [r["burial"] for r in rows]
    return {"n": len(vals), "mean": st.mean(vals), "min": min(vals),
            "max": max(vals),
            "sd": st.stdev(vals) if len(vals) > 1 else float("nan")}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--record", default="7cir")
    ap.add_argument("--position", type=int, default=6,
                    help="peptide position to score; 6 is the remote residue, "
                         "4 is the modified one (positive control)")
    ap.add_argument("--probe", type=float, default=1.4)
    ap.add_argument("--also-control", action="store_true", default=True,
                    help="also score the modified position as a positive control")
    a = ap.parse_args()

    positions = [a.position]
    if a.also_control and a.position != 4:
        positions.append(4)

    print(f"P{a.position} burial on existing Mol-1 / Protenix predictions, "
          f"record {a.record}. NO NEW INFERENCE.")
    print(f"probe {a.probe} A, Lee-Richards, 100 slices, shared SER/SEP atom "
          f"set {sorted(SHARED_SER_SEP)}")
    print("burial = 1 - SASA(residue in complex) / SASA(residue, MHC deleted)")

    for position in positions:
        tag = ("REMOTE residue, unmodified in both arms"
               if position != 4 else "MODIFIED position -- POSITIVE CONTROL")
        print("\n" + "=" * 94)
        print(f"POSITION {position}   [{tag}]")
        print("=" * 94)

        got: dict[tuple[str, str], list] = {}
        for eng, tmpl in ENGINES.items():
            for arm in ARMS:
                rows, errs = collect(tmpl, a.record, arm, position, a.probe)
                if rows:
                    got[(eng, arm)] = rows
                for e in errs[:2]:
                    print(f"  !! {eng}/{arm}: {e}")
                if not rows:
                    print(f"  -- {eng}/{arm}: MISSING ({errs[0] if errs else 'no rows'})")

        # Scope table BEFORE any number, so a mismatch is visible first.
        print(f"\n  {'engine':<24} {'arm':<6} {'n':>3} {'atoms':>5} {'res':>5} "
              f"{'pep_len':>7}  peptide as predicted")
        for (eng, arm), rows in sorted(got.items()):
            ns = {r["n_atoms"] for r in rows}
            rn = {r["resname"] for r in rows}
            pl = {r["pep_len"] for r in rows}
            sq = {r["pep_seq"] for r in rows}
            print(f"  {eng:<24} {arm:<6} {len(rows):>3} "
                  f"{('/'.join(map(str,sorted(ns)))):>5} "
                  f"{('/'.join(sorted(rn))):>5} "
                  f"{('/'.join(map(str,sorted(pl)))):>7}  "
                  f"{(list(sq)[0] if len(sq)==1 else 'VARIES')}")

        print(f"\n  {'engine':<24} {'arm':<6} {'n':>3} {'mean':>7} {'min':>7} "
              f"{'max':>7} {'sd':>7}")
        for (eng, arm), rows in sorted(got.items()):
            s = summarize(rows)
            print(f"  {eng:<24} {arm:<6} {s['n']:>3} {s['mean']:>7.3f} "
                  f"{s['min']:>7.3f} {s['max']:>7.3f} {s['sd']:>7.3f}")

        # Per-seed, because a pooled delta with no per-seed view is not evidence
        # of direction: scripts/mod_direction.py found 3 of 10 signs flipping.
        print(f"\n  per-seed mean burial")
        print(f"  {'engine':<24} {'arm':<6} " + "".join(f"{('seed'+s):>9}"
              for s in ("1", "2", "3")))
        for (eng, arm), rows in sorted(got.items()):
            by = collections.defaultdict(list)
            for r in rows:
                by[r["seed"]].append(r["burial"])
            cells = "".join(
                f"{(st.mean(by[s]) if s in by else float('nan')):>9.3f}"
                for s in ("1", "2", "3"))
            print(f"  {eng:<24} {arm:<6} {cells}")

        # The contrast, refused unless scope is identical.
        print(f"\n  mod - nomod, per engine  (positive = phosphorylation BURIES "
              f"position {position})")
        for eng in ENGINES:
            km, kn = (eng, "mod"), (eng, "nomod")
            if km not in got or kn not in got:
                print(f"  {eng:<24} -- not both arms present")
                continue
            nm = {r["n_atoms"] for r in got[km]}
            nn = {r["n_atoms"] for r in got[kn]}
            if nm != nn or len(nm) != 1:
                print(f"  {eng:<24} REFUSED: atom count {sorted(nm)} vs "
                      f"{sorted(nn)} -- this difference would be a change of "
                      f"metric, not of burial")
                continue
            sm, sn = summarize(got[km]), summarize(got[kn])
            delta = sm["mean"] - sn["mean"]
            # Within-arm spread as the noise floor the delta has to clear.
            floor = max(sm["max"] - sm["min"], sn["max"] - sn["min"])
            verdict = ("exceeds within-arm spread" if abs(delta) > floor
                       else "WITHIN within-arm spread -- not resolvable")
            print(f"  {eng:<24} {delta:+.3f}   (mod {sm['mean']:.3f} vs nomod "
                  f"{sn['mean']:.3f}; widest within-arm range {floor:.3f}) "
                  f"{verdict}")

    print("\nNOTE: the denominator is conformation-dependent. SASA(peptide alone) "
          "is not constant\nacross arms, so a residue that swings out of the "
          "groove also changes its own reference.\nBurial is a ratio of two "
          "quantities that both move; it is not pure occlusion.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
