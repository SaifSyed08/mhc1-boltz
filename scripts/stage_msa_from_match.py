#!/usr/bin/env python3
"""Stage MSAs for new records whose heavy chain exactly matches one already run.

WHY THIS EXISTS
---------------
Expanding the cross-engine test from 5 modified records to 29 looked like it
needed 27 new alignments. It does not. The 29 records span only **8 distinct
heavy-chain sequences**, and 2 of those 8 are already on disk from the zhao and
epr runs. That covers 9 records -- including the first two citrulline records
this project has ever run.

The heavy chain is the MHC, so it is shared across every record carrying the
same allele construct. The only per-record piece is the peptide, whose "MSA" is
one sequence: a 9-mer has no homologs, and the staged file for an already-run
record is literally two lines, `>query` and the sequence. So staging a new
record is a copy of two big alignments plus two trivial generated files.

WHAT IT REFUSES TO DO
---------------------
It copies a heavy-chain or b2m alignment **only** when the new record's
sequence is byte-identical to the source record's. Not same length, not similar
-- identical. A near-match would silently hand a record another allele's
alignment, which is the same failure class as the entity-rotation bug that gave
every chain another chain's alignment and surfaced only as a downstream
`MSA query/size mismatch`. Here it would not even error, it would just quietly
degrade the prediction, so the check is exact and the script exits non-zero
rather than staging a partial set.

It also does not invent peptide alignments for anything but the peptide: the
generated single-sequence files are written only for the chain the selection
marks as the peptide.

LAYOUT PRODUCED, mirroring what the runs already use:
  <out>/<family>/<record>_<arm>/msa/<e>/<e>/non_pairing.a3m
  <out>/<family>/<record>_<arm>/msa/complex/<e>/pairing.a3m

Entity numbering here is arbitrary on purpose. scripts/protenix_inject_msa.py
discovers entity directories and matches them to chains BY QUERY SEQUENCE, so
the numbering carries no meaning and cannot rotate.

Usage:
  python3 scripts/stage_msa_from_match.py \\
      --family cf0 --source-family zhao --source-record 7ciq_mod \\
      --records 3b6s,3dtx,7cir,7cis,7dyn
"""
from __future__ import annotations

import argparse
import json
import pathlib
import shutil
import sys

SEL = pathlib.Path("data/chain_selection.json")
IN_MSA = pathlib.Path("runs/protenix/inputs_msa")


def read_query(a3m: pathlib.Path) -> str | None:
    """First record's sequence, which an a3m always carries as the query."""
    seen = False
    out: list[str] = []
    for line in a3m.read_text().splitlines():
        if line.startswith(">"):
            if seen:
                break
            seen = True
            continue
        if seen:
            out.append(line.strip())
    return "".join(out).upper() or None


def source_alignments(src: pathlib.Path):
    """Map query sequence -> (unpaired path, paired path) for a staged record."""
    base = src / "msa"
    found: dict[str, tuple[pathlib.Path, pathlib.Path | None]] = {}
    for ent in sorted(p for p in base.glob("*") if p.is_dir()):
        if ent.name == "complex":
            continue
        unp = next(ent.rglob("non_pairing.a3m"), None)
        if unp is None:
            continue
        q = read_query(unp)
        if q is None:
            continue
        paired = base / "complex" / ent.name / "pairing.a3m"
        found[q] = (unp, paired if paired.is_file() else None)
    return found


def write_peptide(dst_dir: pathlib.Path, ent: str, seq: str) -> None:
    """A peptide has no homologs: the staged file is the query, and the paired
    form adds the all-gap DUMMY row the runs already contain."""
    unp = dst_dir / "msa" / ent / ent
    unp.mkdir(parents=True, exist_ok=True)
    (unp / "non_pairing.a3m").write_text(f">query\n{seq}\n")
    pair = dst_dir / "msa" / "complex" / ent
    pair.mkdir(parents=True, exist_ok=True)
    (pair / "pairing.a3m").write_text(
        f">query\n{seq}\n"
        f">DUMMY_1/\t0\t0.000\t0.000E+00\t-1\t0\t0\t-1\t0\t0_1\n"
        f"{'-' * len(seq)}\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--family", required=True)
    ap.add_argument("--source-family", required=True)
    ap.add_argument("--source-record", required=True,
                    help="e.g. 7ciq_mod -- a record already staged")
    ap.add_argument("--records", required=True, help="comma separated PDB ids")
    ap.add_argument("--arms", default="mod,nomod")
    ap.add_argument("--input-json", type=pathlib.Path, required=True,
                    help="the built input JSON for this family. The peptide "
                         "query is taken from here, never re-derived: "
                         "peptide_seq in chain_selection writes a modified "
                         "residue as X, while the input declares the PARENT "
                         "letter (S for SEP, R for CIR). Deriving it here "
                         "would duplicate that mapping and could disagree "
                         "with what is actually being predicted.")
    ap.add_argument("--out", type=pathlib.Path, default=IN_MSA)
    a = ap.parse_args()

    src = a.out / a.source_family / a.source_record
    if not (src / "msa").is_dir():
        print(f"!! source {src}/msa does not exist")
        return 2
    avail = source_alignments(src)
    if not avail:
        print(f"!! no alignments found under {src}/msa")
        return 2
    print(f"source {a.source_family}/{a.source_record} carries "
          f"{len(avail)} alignment(s): "
          + ", ".join(f"len {len(q)}" for q in sorted(avail, key=len)))

    sel = {k.upper(): v for k, v in json.loads(SEL.read_text()).items()}

    # Peptide query per record-arm, straight from the built input.
    recs = json.loads(a.input_json.read_text())
    if isinstance(recs, dict):
        recs = [recs]
    chains_of: dict[str, list[str]] = {}
    for rec in recs:
        cs = [c["proteinChain"]["sequence"] for c in rec["sequences"]
              if "proteinChain" in c]
        if cs:
            chains_of[rec["name"].lower()] = cs
    problems: list[str] = []
    staged = 0

    # Every chain comes from the BUILT INPUT, not from chain_selection.
    # chain_selection has no b2m_seq key at all, so an earlier version of this
    # script read e.get("b2m_seq") -> None and silently staged no beta-2
    # microglobulin alignment. protenix_inject_msa.py then refused to write,
    # which is the layered check working, but the right fix is to take the
    # chains from what is actually being predicted.
    for rid in [r.strip() for r in a.records.split(",") if r.strip()]:
        if rid.upper() not in sel:
            problems.append(f"{rid}: not in chain_selection.json")
            continue
        for arm in [x.strip() for x in a.arms.split(",") if x.strip()]:
            key = f"{rid}_{arm}".lower()
            chains = chains_of.get(key)
            if not chains:
                problems.append(f"{rid}_{arm}: not in {a.input_json.name}")
                continue
            pep = min(chains, key=len)
            dst = a.out / a.family / f"{rid}_{arm}"
            bad = [c for c in chains if c is not pep and c not in avail]
            if bad:
                for c in bad:
                    near = [q for q in avail if len(q) == len(c)]
                    problems.append(
                        f"{rid}_{arm}: a {len(c)}-residue chain is not "
                        f"byte-identical to any source alignment"
                        + ("; a same-length one exists, which is NOT good "
                           "enough" if near else ""))
                continue
            ent = 0
            for c in chains:
                if c is pep:
                    continue
                unp_src, pair_src = avail[c]
                d = dst / "msa" / str(ent) / str(ent)
                d.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(unp_src, d / "non_pairing.a3m")
                if pair_src is not None:
                    pd = dst / "msa" / "complex" / str(ent)
                    pd.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(pair_src, pd / "pairing.a3m")
                ent += 1
            write_peptide(dst, str(ent), pep)
            staged += 1

    if problems:
        print(f"\n!! {len(problems)} problem(s); NOTHING further staged for "
              f"those records:")
        for p in problems:
            print(f"   {p}")

    print(f"\nstaged {staged} record-arm director{'y' if staged == 1 else 'ies'} "
          f"under {a.out / a.family}")
    if problems:
        print("exiting non-zero: a partial MSA set is worse than none, because "
              "the run would succeed and quietly use the wrong alignment")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
