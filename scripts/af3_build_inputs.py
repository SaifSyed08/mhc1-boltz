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

FOURTH DIFFERENCE, found the hard way on 2026-12-11: job names are NOT unique
across the Protenix input files. 7cir_mod appears in zhao.json, zhao_msa.json,
cf0.json, cf0_msa.json, cf1.json and cf1_msa.json -- six jobs, six different
MSA regimes, one name. Writing to "{out}/{name}.json" silently collapsed 142
jobs into 66 files, each holding whichever family happened to be converted
last, and the script cheerfully printed "wrote 142". Output is therefore
namespaced by source family and an existing path is a hard error, never an
overwrite. An MSA-free arm quietly standing in for an MSA-enabled one is the
same silent-divergence failure this script was written to prevent.

MSA REGIME. --msa reuses the ColabFold alignments already on disk, so an AF3
arm can be compared against the MSA-ENABLED Mol-1 and Protenix burial numbers
rather than only against the MSA-free ones. It inlines non_pairing.a3m as
unpairedMsa and sets pairedMsa to "" deliberately: Protenix's pairing.a3m is
ragged across chains (2806 rows for the MHC and b2m chains, 4 for the peptide,
one of them a DUMMY), and AF3 treats row i of each chain's pairedMsa as already
paired. Feeding it ragged paired alignments would pair real MHC homologs
against a dummy peptide row. Unpaired-only is the honest subset, and it is the
channel that carries the depth: the peptide alignment is one row in every
regime we have, which is why MHC-chain depth is the only thing depth arms here
have ever varied.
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


# AF3 renders any modified residue it cannot map to a parent one-letter code as
# 'X' in the query sequence, then refuses the run because the MSA's first
# sequence no longer matches:
#   ValueError: First MSA sequence EPRSPSHSM is not the query_sequence='EPRXPSHSM'
# That killed 7s79_mod on job 3683561 after the other records had already run.
# The cause is in AF3's own table: alphafold3/constants/residue_names.py maps
# 'SEP' -> 'S' but has no entry for 'E7P'. 7S79's position-4 residue is E7P,
# (2S)-2-amino-4-phosphonobutanoic acid -- a non-hydrolysable phosphonate
# mimetic whose phosphorus is bonded to CARBON, with a side chain one methylene
# longer than phosphoserine. It has no standard parent, so AF3 is right to
# refuse it, and substituting SEP would quietly swap a phosphonate for a
# phosphoester and make every downstream "phospho" claim about a compound the
# crystal does not contain. Refuse at build time instead of hours into the run.
AF3_PARENT_MAPPED = frozenset((
    "SEP", "TPO", "PTR",          # phospho-Ser/Thr/Tyr: parents S, T, Y
    "CIR", "MSE", "HY3", "CSO", "CME", "MLY", "OCS", "SAC", "ALY",
))
AF3_UNMAPPED_REASON = {
    "E7P": "(2S)-2-amino-4-phosphonobutanoic acid: C-P phosphonate mimetic, "
           "side chain one CH2 longer than SEP, no standard parent residue",
}


def check_af3_mappable(code, record_id):
    """Die loudly on a ptmType AF3 cannot map to a parent one-letter code."""
    if code in AF3_PARENT_MAPPED:
        return code
    why = AF3_UNMAPPED_REASON.get(code, "not in this script's verified-mappable set")
    raise ValueError(
        f"{record_id}: modification {code!r} has no parent one-letter code in AF3's "
        f"residue_names.py, so AF3 would render the query with 'X' and then refuse the "
        f"run on an MSA/query mismatch. {why}. Do NOT substitute a different CCD code to "
        f"get past this -- that changes the molecule. Either exclude this record from the "
        f"AF3 comparison and say so, or supply it through AF3's user-CCD path (which this "
        f"script does not use; DIALECT/VERSION above declare that)."
    )


def read_a3m(path):
    """Read a ColabFold a3m into the string AF3 wants, or die loudly.

    No silent fallback to MSA-free: a missing alignment must stop the build,
    because an arm labelled MSA-enabled that is quietly MSA-free is worse than
    no arm at all.
    """
    p = pathlib.Path(path)
    if not p.is_file():
        raise FileNotFoundError(
            f"alignment {p} is missing. Refusing to fall back to MSA-free: "
            f"that would label an MSA-free arm as MSA-enabled.")
    text = p.read_text()
    depth = sum(1 for line in text.splitlines() if line.startswith(">"))
    if depth < 1:
        raise ValueError(f"alignment {p} has no sequences")
    return text, depth


def convert_job(job, msa_free=True):
    name = job.get("name") or job.get("job_name")
    if not name:
        raise ValueError("job has no name")

    sequences = []
    depths = []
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
                {"ptmType": check_af3_mappable(strip_ccd(m["ptmType"]), name),
                 "ptmPosition": int(m["ptmPosition"])}
                for m in mods
            ]
        # Both, or neither -- AF3 rejects one alone. templates: [] is what makes
        # the run template-free, matching every other arm in this project.
        protein["templates"] = []
        if msa_free == "reuse":
            src = pc.get("unpairedMsaPath")
            if not src:
                raise ValueError(
                    f"{name}: --msa was asked for but this job has no "
                    f"unpairedMsaPath. It is an MSA-free Protenix input; "
                    f"convert it without --msa or point --inputs at the "
                    f"*_msa.json family.")
            text, depth = read_a3m(src)
            protein["unpairedMsa"] = text
            protein["pairedMsa"] = ""  # see MSA REGIME in the module docstring
            depths.append(depth)
        else:
            protein["unpairedMsa"] = ""
            protein["pairedMsa"] = ""
            depths.append(1)
        sequences.append({"protein": protein})

    seeds = job.get("modelSeeds") or job.get("seeds") or [1]
    return {
        "name": name,
        "modelSeeds": [int(s) for s in seeds],
        "sequences": sequences,
        "dialect": DIALECT,
        "version": VERSION,
    }, depths


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", default="runs/protenix/inputs",
                    help="directory of Protenix input JSONs")
    ap.add_argument("--out", default="runs/af3/inputs",
                    help="output directory; one JSON per job, as AF3 prefers")
    ap.add_argument("--seeds", default="1,2,3")
    ap.add_argument("--msa", action="store_true",
                    help="inline the ColabFold alignments already on disk "
                         "(unpairedMsaPath) instead of forcing MSA-free. Off by "
                         "default: compute nodes have no network. Use this for "
                         "the arm that is comparable to the MSA-enabled Mol-1 "
                         "and Protenix burial numbers.")
    ap.add_argument("--only", default="",
                    help="comma-separated record prefixes to convert, e.g. "
                         "7cir,7ciq. Empty means every job in --inputs.")
    args = ap.parse_args()

    src = pathlib.Path(args.inputs)
    dst = pathlib.Path(args.out)
    dst.mkdir(parents=True, exist_ok=True)
    seeds = [int(s) for s in args.seeds.split(",") if s.strip()]

    only = {s.strip().lower() for s in args.only.split(",") if s.strip()}
    mode = "reuse" if args.msa else "free"

    n = 0
    mods_seen = {}
    depth_rows = []
    per_family = {}
    # family -> record -> arm -> job, so the pair check compares arms WITHIN one
    # MSA regime. Comparing 7cir_mod from zhao_msa against 7cir_nomod from cf0
    # would pass every assertion below and still be two different experiments.
    for f in sorted(src.glob("*.json")):
        family = f.stem
        jobs = json.loads(f.read_text())
        if isinstance(jobs, dict):
            jobs = [jobs]
        fam_dir = dst / family
        for job in jobs:
            job = dict(job)
            name = job.get("name") or job.get("job_name") or ""
            if only and name.rsplit("_", 1)[0].lower() not in only:
                continue
            job["modelSeeds"] = seeds
            out, depths = convert_job(job, msa_free=mode)
            fam_dir.mkdir(parents=True, exist_ok=True)
            path = fam_dir / f"{out['name']}.json"
            if path.exists():
                print(f"!! {path} already exists. Job names collide WITHIN "
                      f"{family}.json, which the namespacing cannot fix. "
                      f"Refusing to overwrite.", file=sys.stderr)
                return 1
            path.write_text(json.dumps(out, indent=2) + "\n")
            n += 1
            depth_rows.append((family, out["name"], depths))
            per_family.setdefault(family, {}).setdefault(
                out["name"].rsplit("_", 1)[0], {})[
                    out["name"].rsplit("_", 1)[-1]] = out
            for s in out["sequences"]:
                for m in s["protein"].get("modifications", []):
                    mods_seen[m["ptmType"]] = mods_seen.get(m["ptmType"], 0) + 1

    print(f"wrote {n} AF3 job files under {dst}, namespaced by source family")
    for family in sorted(per_family):
        print(f"  {family:<22} {len(per_family[family])} records")
    print(f"MSA regime: {'reuse of ColabFold unpairedMsa' if args.msa else 'MSA-FREE'}")
    print(f"modification codes emitted (bare CCD, no CCD_ prefix): "
          f"{mods_seen or '(none)'}")
    if any(k.startswith("CCD_") for k in mods_seen):
        print("!! a CCD_ prefix survived; AF3 would reject it", file=sys.stderr)
        return 1

    # Realized alignment depth per chain, printed rather than assumed. The
    # peptide chain is one row in every regime this project has; a depth arm
    # that leaves it at one row has varied only the MHC and b2m alignments,
    # which are IDENTICAL across the Zhao records and so cannot discriminate
    # them. Printing the depths is what stopped that being claimed again.
    if args.msa:
        print("realized unpaired alignment depth per chain (A, B, C ...):")
        for family, name, depths in depth_rows:
            print(f"  {family:<22} {name:<14} {depths}")

    # The pair check that matters: for each record, the mod and nomod arms must
    # differ ONLY in the modification list. protenix_build_inputs.py asserts
    # this for its own output; re-asserting after conversion catches a bug
    # introduced by the conversion itself.
    bad = 0
    for family in sorted(per_family):
        for rec, arms in sorted(per_family[family].items()):
            if {"mod", "nomod"} - set(arms):
                continue
            a, b = arms["mod"], arms["nomod"]
            sa = [s["protein"]["sequence"] for s in a["sequences"]]
            sb = [s["protein"]["sequence"] for s in b["sequences"]]
            ma = any("modifications" in s["protein"] for s in a["sequences"])
            mb = any("modifications" in s["protein"] for s in b["sequences"])
            # The alignments must match too, or the arms differ in MSA as well
            # as in chemistry and the contrast is confounded.
            msa_a = [s["protein"].get("unpairedMsa", "") for s in a["sequences"]]
            msa_b = [s["protein"].get("unpairedMsa", "") for s in b["sequences"]]
            ok = (sa == sb) and not mb and (msa_a == msa_b)
            bad += 0 if ok else 1
            print(f"  pair {family}/{rec}: sequences identical={sa == sb} "
                  f"alignments identical={msa_a == msa_b} "
                  f"mod-arm declares={ma} nomod-arm declares={mb}  "
                  f"{'OK' if ok else 'BAD'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
