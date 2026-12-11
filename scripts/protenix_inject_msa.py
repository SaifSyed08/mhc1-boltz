#!/usr/bin/env python3
"""Point each proteinChain of a Protenix input at the MSAs already on disk.

`protenix msa` writes the searches but does not rewrite the input JSON, so
`protenix pred --use_msa true` has nothing to read. It lays out, per record:

    <msa_root>/<record_name>/msa/<entity_idx>/<entity_idx>/non_pairing.a3m
    <msa_root>/<record_name>/msa/complex/<entity_idx>/pairing.a3m

which are exactly the two keys the web-service parser sets
(colab_request_parser.py:208-235): unpairedMsaPath and pairedMsaPath.

WHY THIS MATCHES BY SEQUENCE AND NOT BY INDEX
---------------------------------------------
<entity_idx> is the MSA pipeline's own entity numbering, and it is NOT the
position of the chain in the record's "sequences" list. On the epr family the
two orderings differ by a rotation: entity 0 holds the 9-mer peptide's
alignment while sequences[0] is the 275-residue heavy chain. Wiring by index
therefore hands every chain another chain's MSA. Protenix and Mol-1 both catch
it, but only as

    ValueError: MSA query/size mismatch for polypeptide(L)

which reads like a corrupt or empty alignment rather than a crossed wire, and
which cost a full debugging cycle (jobs 3665227 and 3665228, 0 of 24 and 0 of
120 structures written). The zhao family happened to run clean because its
chain order coincided, so an index-based script passes its own smoke test and
fails silently on the family that matters.

So: read the query line out of each a3m, and give a chain only the MSA whose
query is character-for-character its own sequence. That makes the crossed-wire
class of bug unrepresentable instead of merely detected downstream. Refuse to
write if any chain is unmatched, if a file is absent, or if the paired and
unpaired alignments for one entity disagree about the query.

Usage: protenix_inject_msa.py <in.json> <msa_root> <out.json>
"""
from __future__ import annotations  # login-node python3 predates PEP 604

import json
import pathlib
import sys

_STRIP = str.maketrans("", "", "-.\n\r \t")


def a3m_query(path: pathlib.Path) -> str | None:
    """The query sequence of an a3m: the first record after the first header."""
    if not path.is_file():
        return None
    out, seen_header = [], False
    with path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                if seen_header:
                    break
                seen_header = True
                continue
            if seen_header:
                out.append(line.translate(_STRIP))
    return "".join(out).upper() or None


def main() -> int:
    in_json, msa_root, out_json = (pathlib.Path(a) for a in sys.argv[1:4])
    records = json.loads(in_json.read_text())
    if isinstance(records, dict):
        records = [records]

    problems, wired = [], 0
    for rec in records:
        name = rec["name"]
        base = msa_root / name / "msa"

        # Collect every entity directory on disk and the query it carries.
        by_query: dict[str, tuple[pathlib.Path, pathlib.Path]] = {}
        clashes: set[str] = set()
        for ent_dir in sorted(p for p in base.glob("*") if p.is_dir()):
            idx = ent_dir.name
            if idx == "complex":
                continue
            unpaired = ent_dir / idx / "non_pairing.a3m"
            paired = base / "complex" / idx / "pairing.a3m"
            qu, qp = a3m_query(unpaired), a3m_query(paired)
            if qu is None:
                problems.append(f"{name}: no query in {unpaired}")
                continue
            if qp is None:
                problems.append(f"{name}: no query in {paired}")
                continue
            if qu != qp:
                problems.append(
                    f"{name}: entity {idx} paired/unpaired queries differ "
                    f"({len(qp)} vs {len(qu)} residues)"
                )
                continue
            if qu in by_query:
                clashes.add(qu)
            by_query[qu] = (unpaired, paired)

        for i, ent in enumerate(rec.get("sequences", [])):
            chain = ent.get("proteinChain")
            if chain is None:
                continue
            seq = chain["sequence"].translate(_STRIP).upper()
            hit = by_query.get(seq)
            if hit is None:
                have = ", ".join(str(len(q)) for q in by_query) or "none"
                problems.append(
                    f"{name}: sequences[{i}] ({len(seq)} residues) has no MSA "
                    f"whose query matches it; entity queries on disk: {have}"
                )
                continue
            if seq in clashes:
                # Identical sequences share one alignment; that is correct, and
                # noted only so the log explains the many-to-one mapping.
                print(f"   note: {name} sequences[{i}] shares an MSA with an "
                      f"identical chain ({len(seq)} residues)")
            chain["unpairedMsaPath"] = str(hit[0].resolve())
            chain["pairedMsaPath"] = str(hit[1].resolve())
            wired += 1

    if problems:
        print(f"!! {len(problems)} problem(s); refusing to write an input that "
              f"would run MSA-free or with crossed alignments:")
        for m in problems[:12]:
            print(f"   {m}")
        if len(problems) > 12:
            print(f"   ... and {len(problems) - 12} more")
        return 1

    out_json.write_text(json.dumps(records, indent=2))
    print(f"{out_json}: {len(records)} record(s), {wired} chain(s) wired "
          f"(matched by query sequence)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
