#!/usr/bin/env python3
"""Convert the Protenix/Mol-1 input JSONs into AlphaFold 3 input JSONs.

Derived from the Protenix inputs rather than rebuilt from the PDB, so all three
models provably see the same sequences, the same chain order and the same
declared chemistry. Rebuilding independently is how arms silently diverge.

THREE DIFFERENCES THAT WILL BITE, all verified against the upstream
google-deepmind/alphafold3 docs/input.md rather than assumed:

1. ptmType carries NO "CCD_" prefix. Protenix and Mol-1 want "CCD_SEP"; AF3
   wants "SEP". The AF3 docs say each modification is "specified using its CCD
   code", and every example is a bare code ({"ptmType": "HY3", ...}). Passing
   "CCD_SEP" to AF3 would be an unknown component, which is exactly the kind of
   silent arm-divergence this script exists to prevent.

2. The chain wrapper differs. Protenix uses {"proteinChain": {...}} with a
   "count" field; AF3 uses {"protein": {"id": "A", ...}} where id is the chain
   letter and a list of ids means a homomer.

3. MSA-free is explicit, not a flag. Per docs/input.md, setting BOTH
   "unpairedMsa" and "pairedMsa" to "" makes the MSA input just the query
   sequence -- "equivalent to running completely MSA-free". They must both be
   set or neither. There is no --use_msa false for AF3; omitting them makes AF3
   go and build an MSA, which would both break the matched comparison and fail
   on a node with no network.

Chain ids are assigned in input order, which protenix_build_inputs.py already
fixes as MHC, b2m, peptide, so predictions come out as A/B/C in every arm and
the downstream scorers need no per-model special-casing.
"""
import argparse
import json
import pathlib
import sys

# AF3's dialect/version pair. Version 1 is the base schema; 2 and 3 add fields
# we do not use (userCCDPath etc.), so 1 is the honest declaration.
DIALECT = "alphafold3"
VERSION = 1


def strip_ccd(ptm_type):
    """'CCD_SEP' -> 'SEP'. AF3 takes the bare CCD code."""
    return ptm_type[4:] if ptm_type.startswith("CCD_") else ptm_type


def convert_job(job, msa_free=True):
    name = job.get("name") or job.get("job_name")
    if not name:
        raise ValueError("job has no name")

    sequences = []
    chain_id = ord("A")
    for entry in job.get("sequences", []):
        if "proteinChain" not in entry:
            raise ValueError(
                f"{name}: only proteinChain is handled, got {list(entry)}. "
                "This family is protein-only; a ligand or ion would need adding "
                "here deliberately rather than silently dropped.")
        pc = entry["proteinChain"]
        count = int(pc.get("count", 1))
        ids = [chr(chain_id + i) for i in range(count)]
        chain_id += count

        protein = {
            "id": ids if count > 1 else ids[0],
            "sequence": pc["sequence"],
        }
        mods = pc.get("modifications") or []
        if mods:
            protein["modifications"] = [
                {"ptmType": strip_ccd(m["ptmType"]),
                 "ptmPosition": int(m["ptmPosition"])}
                for m in mods
            ]
        if msa_free:
            # Both, or neither -- AF3 rejects one alone.
            protein["unpairedMsa"] = ""
            protein["pairedMsa"] = ""
            protein["templates"] = []
        sequences.append({"protein": protein})

    seeds = job.get("modelSeeds") or job.get("seeds") or [1]
    return {
        "name": name,
        "modelSeeds": [int(s) for s in seeds],
        "sequences": sequences,
        "dialect": DIALECT,
        "version": VERSION,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default="runs/protenix/inputs",
                    help="directory of Protenix input JSONs")
    ap.add_argument("--out", default="runs/af3/inputs",
                    help="output directory; one JSON per job, as AF3 prefers")
    ap.add_argument("--seeds", default="1,2,3")
    ap.add_argument("--with-msa", action="store_true",
                    help="do NOT force MSA-free. Off by default: compute nodes "
                         "have no network and MSA-free is the matched regime.")
    args = ap.parse_args()

    src = pathlib.Path(args.inputs)
    dst = pathlib.Path(args.out)
    dst.mkdir(parents=True, exist_ok=True)
    seeds = [int(s) for s in args.seeds.split(",") if s.strip()]

    n = 0
    mods_seen = {}
    for f in sorted(src.glob("*.json")):
        jobs = json.loads(f.read_text())
        if isinstance(jobs, dict):
            jobs = [jobs]
        for job in jobs:
            job = dict(job)
            job["modelSeeds"] = seeds
            out = convert_job(job, msa_free=not args.with_msa)
            (dst / f"{out['name']}.json").write_text(json.dumps(out, indent=2) + "\n")
            n += 1
            for s in out["sequences"]:
                for m in s["protein"].get("modifications", []):
                    mods_seen[m["ptmType"]] = mods_seen.get(m["ptmType"], 0) + 1

    print(f"wrote {n} AF3 job files to {dst}")
    print(f"modification codes emitted (bare CCD, no CCD_ prefix): "
          f"{mods_seen or '(none)'}")
    if any(k.startswith("CCD_") for k in mods_seen):
        print("!! a CCD_ prefix survived; AF3 would reject it", file=sys.stderr)
        return 1

    # The pair check that matters: for each record, the mod and nomod arms must
    # differ ONLY in the modification list. protenix_build_inputs.py asserts
    # this for its own output; re-asserting after conversion catches a bug
    # introduced by the conversion itself.
    by_record = {}
    for f in sorted(dst.glob("*.json")):
        d = json.loads(f.read_text())
        stem = d["name"]
        rec = stem.rsplit("_", 1)[0]
        by_record.setdefault(rec, {})[stem.rsplit("_", 1)[-1]] = d
    bad = 0
    for rec, arms in sorted(by_record.items()):
        if {"mod", "nomod"} - set(arms):
            continue
        a, b = arms["mod"], arms["nomod"]
        sa = [s["protein"]["sequence"] for s in a["sequences"]]
        sb = [s["protein"]["sequence"] for s in b["sequences"]]
        ma = any("modifications" in s["protein"] for s in a["sequences"])
        mb = any("modifications" in s["protein"] for s in b["sequences"])
        ok = (sa == sb) and not mb
        bad += 0 if ok else 1
        print(f"  pair {rec}: sequences identical={sa == sb} "
              f"mod-arm declares={ma} nomod-arm declares={mb}  "
              f"{'OK' if ok else 'BAD'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
