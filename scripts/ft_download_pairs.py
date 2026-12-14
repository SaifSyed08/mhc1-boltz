#!/usr/bin/env python3
"""Download the mmCIF files for the fine-tune pair list. Resumable, polite (1 request/0.3 s),
verifies each file parses with gemmi, and writes nothing into the repo.

    python3 scripts/ft_download_pairs.py data/processed/ft_pairs_best69.json <out_dir>
"""
import json, sys, time, urllib.request
from pathlib import Path
import gemmi

pairs = json.load(open(sys.argv[1]))
out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
ids = sorted({p[k].lower() for p in pairs for k in ("PDBID_1", "PDBID_2")})
bad = []
for n, i in enumerate(ids, 1):
    f = out / f"{i}.cif"
    if not f.exists() or f.stat().st_size < 1000:
        try:
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{i.upper()}.cif", f)
        except Exception as e:
            bad.append((i, f"download: {e}")); continue
        time.sleep(0.3)
    try:
        gemmi.read_structure(str(f))
    except Exception as e:
        bad.append((i, f"parse: {e}"))
    if n % 20 == 0:
        print(f"{n}/{len(ids)}", flush=True)
print(f"done: {len(ids) - len(bad)}/{len(ids)} ok; failures: {bad}")
sys.exit(1 if bad else 0)
