"""Are the catastrophic peptide samples detectable WITHOUT the answer?

If a 15 A peptide sample also has a wrecked groove or bad internal geometry,
a trivial filter catches it and DeepRank-as-rejector is easy. If it has a
clean groove and clean internals, the bad pose is geometrically plausible and
rejection is as hard as selection.
"""
import json, pathlib, statistics as st
import numpy as np
RUNS = pathlib.Path("runs/eval_val99")
rows = {}
for d in sorted(RUNS.glob("bon_pre_s*")):
    for f in sorted(d.glob("val_peptide_rank*.jsonl")):
        for line in f.read_text().splitlines():
            if not line.strip():
                continue
            r = json.loads(line)
            if r.get("sanity") or r.get("pep_rmsd") is None:
                continue
            rid = r["record_id"]
            n = len(r["pep_rmsd"])
            for i in range(n):
                rows.setdefault(rid, []).append((
                    r["pep_rmsd"][i],
                    (r.get("groove_rmsd") or [None]*n)[i],
                    (r.get("pep_internal") or [None]*n)[i],
                    (r.get("lddt_intra") or [None]*n)[i],
                ))

TARGETS = ["7wkj", "7ow4", "7ow3", "7ejn", "7s8s"]
print(f"{'record':<8}{'decile':<10}{'pep_rmsd':>10}{'groove':>9}{'pep_int':>9}{'lddt_in':>9}")
for rid in TARGETS:
    v = rows.get(rid)
    if not v:
        continue
    v.sort(key=lambda t: t[0])
    k = max(1, len(v)//10)
    for label, sub in (("best 10%", v[:k]), ("worst 10%", v[-k:])):
        def m(j):
            xs = [t[j] for t in sub if t[j] is not None]
            return st.fmean(xs) if xs else float("nan")
        print(f"{rid:<8}{label:<10}{m(0):>10.2f}{m(1):>9.2f}{m(2):>9.2f}{m(3):>9.3f}")
    print()

# Global: can groove_rmsd or lddt_intra rank-order peptide accuracy within a record?
def spear(a, b):
    ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b))
    ra = ra - ra.mean(); rb = rb - rb.mean()
    den = (np.sqrt((ra**2).sum()) * np.sqrt((rb**2).sum()))
    return float((ra*rb).sum()/den) if den else 0.0

for j, name in ((1, "groove_rmsd"), (2, "pep_internal"), (3, "lddt_intra")):
    cs = []
    for rid, v in rows.items():
        pr = [t[0] for t in v if t[j] is not None]
        sg = [t[j] for t in v if t[j] is not None]
        if len(pr) > 20:
            cs.append(spear(np.array(pr), np.array(sg)))
    if cs:
        print(f"within-record Spearman(pep_rmsd, {name:<13}) median {st.median(cs):+.3f}"
              f"   over {len(cs)} records   (>0 means the signal tracks error)")
