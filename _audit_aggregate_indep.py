#!/usr/bin/env python3
import json, statistics as st, sys
from pathlib import Path

sys.path.insert(0, "scripts")
from protenix_score import deposit, pred_ca, acc_vs_deposit

ROOT = Path("runs/cfcuda")
sel_all = json.loads(Path("data/chain_selection.json").read_text())
struct_dir = Path("data/processed/structures")
RECORDS = ["7ciq", "7cir", "7cis", "7dyn", "7rzd", "7s8a", "7s8f"]

for engine in ("af3msa", "mol1", "boltz2", "opendde_v2", "protenix2msa"):
    all_vals = []
    per_job = {}
    for rid in RECORDS:
        try:
            dep = deposit(rid, sel_all, struct_dir)
        except Exception as e:
            print(f"{engine} {rid}: no deposit {e}")
            continue
        for arm in ("mod", "nomod"):
            name = f"{rid}_{arm}"
            seeds = sorted(ROOT.glob(f"{engine}_{name}_seed*_sample0.pdb"))
            vals = []
            for p in seeds:
                try:
                    pr = pred_ca(p)
                    v, nf, npep = acc_vs_deposit(pr, dep)
                    vals.append(v)
                except ValueError as e:
                    print(f"  !! {engine} {name} {p.name}: {e}")
            per_job[name] = vals
            all_vals.extend(vals)
    print(f"\n=== {engine} ===")
    print(f"  n_values_total(raw, with dup) = {len(all_vals)}")
    print(f"  median(all 42 incl. dup)      = {st.median(all_vals):.3f}")
    print(f"  max                            = {max(all_vals):.3f}")
    # dedup: identify unique underlying prediction clusters by md5 of seed1 pdb file, and only
    # keep ONE arm's values per unique (prediction-file-set) when deposit is ALSO identical
    # (i.e. collapse arms that are literally the same prediction AND same record/deposit).
    # First: dedupe arms that are bit-identical input AND same record (e.g. 7ciq_mod/nomod).
    import hashlib
    def seedhash(name):
        seeds = sorted(ROOT.glob(f"{engine}_{name}_seed*_sample0.pdb"))
        return tuple(hashlib.md5(p.read_bytes()).hexdigest() for p in seeds)
    seen_same_record = {}
    dedup_vals = []
    jobs_kept = []
    for rid in RECORDS:
        hm = seedhash(f"{rid}_mod")
        hn = seedhash(f"{rid}_nomod")
        if hm == hn and hm:
            # same record, same prediction -> keep once
            dedup_vals.extend(per_job.get(f"{rid}_mod", []))
            jobs_kept.append(f"{rid}_mod(==nomod)")
        else:
            dedup_vals.extend(per_job.get(f"{rid}_mod", []))
            dedup_vals.extend(per_job.get(f"{rid}_nomod", []))
            jobs_kept.append(f"{rid}_mod")
            jobs_kept.append(f"{rid}_nomod")
    print(f"  n_values after within-record dedup = {len(dedup_vals)}")
    print(f"  median after within-record dedup   = {st.median(dedup_vals):.3f}")
    print(f"  jobs kept: {jobs_kept}")
