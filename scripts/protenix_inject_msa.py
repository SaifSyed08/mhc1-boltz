#!/usr/bin/env python3
"""Point each proteinChain of a Protenix input at the MSAs already on disk.

`protenix msa` writes the searches but does not rewrite the input JSON, so
`protenix pred --use_msa true` has nothing to read. It lays out, per record:

    <msa_root>/<record_name>/msa/<entity_idx>/<entity_idx>/non_pairing.a3m
    <msa_root>/<record_name>/msa/complex/<entity_idx>/pairing.a3m

which are exactly the two keys the web-service parser sets
(colab_request_parser.py:208-235): unpairedMsaPath and pairedMsaPath. This
writes a new JSON with those keys filled in, and refuses rather than silently
emitting an MSA-free record if a file is missing.

Usage: protenix_inject_msa.py <in.json> <msa_root> <out.json>
"""
import json
import pathlib
import sys


def main() -> int:
    in_json, msa_root, out_json = (pathlib.Path(a) for a in sys.argv[1:4])
    records = json.loads(in_json.read_text())
    if isinstance(records, dict):
        records = [records]

    missing, wired = [], 0
    for rec in records:
        name = rec["name"]
        base = msa_root / name / "msa"
        for i, ent in enumerate(rec.get("sequences", [])):
            chain = ent.get("proteinChain")
            if chain is None:
                continue
            unpaired = base / str(i) / str(i) / "non_pairing.a3m"
            paired = base / "complex" / str(i) / "pairing.a3m"
            for p in (unpaired, paired):
                if not p.is_file():
                    missing.append(str(p))
            chain["unpairedMsaPath"] = str(unpaired.resolve())
            chain["pairedMsaPath"] = str(paired.resolve())
            wired += 1

    if missing:
        print(f"!! {len(missing)} MSA file(s) absent; refusing to write "
              f"an input that would silently run MSA-free:")
        for m in missing[:8]:
            print(f"   {m}")
        return 1

    out_json.write_text(json.dumps(records, indent=2))
    print(f"{out_json}: {len(records)} record(s), {wired} chain(s) wired")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
