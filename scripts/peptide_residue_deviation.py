"""Per-residue peptide CA deviation, mini_esm arm, 180-CA groove frame.

Separates a dangling terminus (error at residue 1 or n) from a register shift
or wrong backbone path (error spread through the middle). Reuses
protenix_score.py's own loaders so the frame matches the reported numbers.
"""
import json, pathlib, sys
import numpy as np
sys.path.insert(0, "scripts")
from structio import GROOVE_180, kabsch_apply, read_ca
from protenix_score import MHC_CH, PEP_CH, deposit

ROOT = pathlib.Path("runs/protenix/protenix_mini_esm_v0.5.0")
sel = json.load(open("data/chain_selection.json"))
struct = pathlib.Path("data/processed/structures")

rows = []
for f in sorted(ROOT.rglob("*_sample_0.cif")):
    job = None
    for part in f.parts:
        if part.endswith(("_mod", "_nomod")):
            job = part
            break
    if job is None or "seed_1" not in str(f):
        continue
    rid = job.split("_")[0]
    try:
        dep = deposit(rid, sel, struct)
        pred = read_ca(f)
    except Exception as e:
        print(f"  skip {job}: {e}")
        continue
    frame = [(p, p + 1) for p in dep["groove_pos"] if p < GROOVE_180]
    pm, dm = [], []
    for k, (pos0, resnum) in enumerate(frame):
        if resnum in pred.get(MHC_CH, {}):
            pm.append(pred[MHC_CH][resnum]); dm.append(dep["groove_ca"][k])
    pp, dp, idx = [], [], []
    for k, pos0 in enumerate(dep["pep_pos"]):
        if pos0 + 1 in pred.get(PEP_CH, {}):
            pp.append(pred[PEP_CH][pos0 + 1]); dp.append(dep["pep_ca"][k]); idx.append(k + 1)
    if len(pm) < 50 or not pp:
        continue
    moved = kabsch_apply(np.array(pm), np.array(dm), np.array(pp))
    dev = np.linalg.norm(moved - np.array(dp), axis=1)
    rows.append((rid, job, len(pp), float(np.sqrt((dev**2).mean())), dev, idx))

print(f"\n{'rec':<6}{'arm':<14}{'n':>3}{'RMSD':>7}   per-residue CA deviation, P1..Pn")
for rid, job, n, rms, dev, idx in sorted(rows):
    arm = job[len(rid)+1:]
    print(f"{rid:<6}{arm:<14}{n:>3}{rms:>7.2f}   " + " ".join(f"{d:5.2f}" for d in dev))

print("\nWhere the error sits (fraction of squared deviation in the last 2 residues):")
for rid, job, n, rms, dev, idx in sorted(rows):
    tot = (dev**2).sum()
    tail = (dev[-2:]**2).sum() / tot if tot else 0
    head = (dev[:2]**2).sum() / tot if tot else 0
    mid = 1 - tail - head
    arm = job[len(rid)+1:]
    print(f"  {rid} {arm:<12} RMSD {rms:5.2f}  first2 {head:5.1%}  middle {mid:5.1%}  last2 {tail:5.1%}")
