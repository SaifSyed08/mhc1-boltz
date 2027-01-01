import json, statistics as s

arms = ["w0_p6", "w0_p4", "w0.1_p6", "w0.1_p4", "w0.3_p6", "w0.3_p4", "w1.0_p6", "w1.0_p4"]
for arm in arms:
    path = f"runs/clashguid_pilot_{arm}/val_peptide_rank0.jsonl"
    try:
        with open(path) as f:
            d = json.loads(f.readline())
    except Exception as e:
        print(f"{arm}: FAILED to read ({e})")
        continue
    r = d["pep_rmsd"]
    print(f"{arm:<10} n={len(r):<3} mean={s.mean(r):.3f} median={s.median(r):.3f} "
          f"min={min(r):.3f} max={max(r):.3f}")
