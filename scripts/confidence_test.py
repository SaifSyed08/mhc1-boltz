"""Does Boltz's own confidence track peptide RMSD?

This is the only non-oracle signal available. Every other field in the
validation rows is computed against the truth, so "best of N" and "pick the
better checkpoint" could only ever be evaluated as oracles. If confidence
tracks peptide RMSD, those become usable rules; if not, they are dead.

Pretrained Boltz-1 with its full MSA, confidence head on (job 3625699).
3 diffusion samples per record, 99 records.

PRE-COMMITTED, before looking:
  H1  across records, higher pep_plddt goes with lower pep_rmsd.
      Clustered by peptide as well, since 99 records are 70 peptides.
  H2  the one that matters: WITHIN a record, picking the sample with the
      highest pep_plddt beats taking an arbitrary sample, and recovers some of
      the gap to the oracle best-of-3. If it recovers nothing, confidence is
      useless for selection even if H1 holds, because H1 could be driven
      entirely by between-record difficulty.
  H3  confidence flags which records fail (>2 A) better than chance.
"""
import json
import pathlib
import random
import statistics as St

ROOT = pathlib.Path.home() / "mhc1-eval-pull" / "eval_val99" / "conf_pre"
REPO = pathlib.Path("C:/Users/Saif Syed/mhc1-boltz")
random.seed(20261130)

ann = json.loads((REPO / "data/annotated_entities.json").read_text())
SEQ = {}
for rid_u, rec in ann.items():
    for e in rec.get("entities", []):
        if e.get("role") == "PEPTIDE":
            SEQ[rid_u.lower()] = (e.get("seq") or "").replace("X", "?")

rows = {}
for f in ROOT.glob("val_peptide_rank*.jsonl"):
    for line in f.read_text().splitlines():
        if line.strip():
            r = json.loads(line)
            if not r.get("sanity"):
                rows[r["record_id"]] = r
IDS = sorted(rows)
print(f"{len(IDS)} records, {len(rows[IDS[0]]['pep_rmsd'])} samples each")


def spearman(x, y):
    def rank(v):
        s = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(s):
            j = i
            while j + 1 < len(s) and v[s[j + 1]] == v[s[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[s[k]] = avg
            i = j + 1
        return r
    rx, ry = rank(x), rank(y)
    mx, my = St.mean(rx), St.mean(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return num / den if den else float("nan")


def perm_p(x, y, n=20000):
    obs = abs(spearman(x, y))
    y2 = list(y)
    hits = 0
    for _ in range(n):
        random.shuffle(y2)
        if abs(spearman(x, y2)) >= obs:
            hits += 1
    return (hits + 1) / (n + 1)


print("\n" + "=" * 74)
print("H1  ACROSS RECORDS (sample-mean per record)")
print("=" * 74)
for field in ("pep_plddt", "all_plddt", "complex_plddt", "pep_pde",
              "complex_pde", "ptm", "iptm", "protein_iptm"):
    if field not in rows[IDS[0]]:
        continue
    def val(i):
        v = rows[i][field]
        return St.mean(v) if isinstance(v, list) else v
    x = [val(i) for i in IDS]
    y = [St.mean(rows[i]["pep_rmsd"]) for i in IDS]
    rho = spearman(x, y)
    # clustered: one point per peptide
    byp = {}
    for i in IDS:
        byp.setdefault(SEQ.get(i, i), []).append(i)
    xc = [St.mean(val(j) for j in v) for v in byp.values()]
    yc = [St.mean(St.mean(rows[j]["pep_rmsd"]) for j in v) for v in byp.values()]
    print(f"  {field:15s} rho = {rho:+.3f}  p = {perm_p(x, y):.4f}   "
          f"| clustered ({len(byp)} peptides) rho = {spearman(xc, yc):+.3f}")

print("\n" + "=" * 74)
print("H2  WITHIN RECORD: can confidence pick the better sample?")
print("=" * 74)
n = len(rows[IDS[0]]["pep_rmsd"])
first = [rows[i]["pep_rmsd"][0] for i in IDS]
meanv = [St.mean(rows[i]["pep_rmsd"]) for i in IDS]
oracle = [min(rows[i]["pep_rmsd"]) for i in IDS]
worst = [max(rows[i]["pep_rmsd"]) for i in IDS]
print(f"  arbitrary sample (sample 0)      median {St.median(first):.3f}")
print(f"  mean of the 3 samples            median {St.median(meanv):.3f}")
print(f"  ORACLE best of 3 (uses truth)    median {St.median(oracle):.3f}")
print(f"  ORACLE worst of 3                median {St.median(worst):.3f}")
print(f"  oracle gap to beat: {St.median(meanv) - St.median(oracle):+.3f} A\n")
for field, better_is in (("pep_plddt", "max"), ("all_plddt", "max"),
                         ("complex_plddt", "max"), ("pep_pde", "min"),
                         ("complex_pde", "min"), ("ptm", "max"), ("iptm", "max")):
    if field not in rows[IDS[0]] or not isinstance(rows[IDS[0]][field], list):
        continue
    sel, agree = [], 0
    for i in IDS:
        c = rows[i][field]
        k = (max if better_is == "max" else min)(range(n), key=lambda j: c[j])
        sel.append(rows[i]["pep_rmsd"][k])
        if rows[i]["pep_rmsd"][k] == min(rows[i]["pep_rmsd"]):
            agree += 1
    rec = ((St.median(meanv) - St.median(sel))
           / (St.median(meanv) - St.median(oracle)) * 100
           if St.median(meanv) != St.median(oracle) else float("nan"))
    print(f"  select by {field:15s} ({better_is}) median {St.median(sel):.3f}"
          f"   picks the true best {agree}/{len(IDS)} (chance {len(IDS)/n:.0f})"
          f"   recovers {rec:+.0f}% of oracle gap")

print("\n" + "=" * 74)
print("H3  does confidence flag the failures (>2.0 A)?")
print("=" * 74)
fail = [i for i in IDS if St.mean(rows[i]["pep_rmsd"]) > 2.0]
ok = [i for i in IDS if St.mean(rows[i]["pep_rmsd"]) <= 2.0]
print(f"  {len(fail)} records above 2.0 A, {len(ok)} below")
for field in ("pep_plddt", "complex_plddt", "pep_pde", "ptm", "iptm"):
    if field not in rows[IDS[0]]:
        continue
    def val(i):
        v = rows[i][field]
        return St.mean(v) if isinstance(v, list) else v
    f_, o_ = [val(i) for i in fail], [val(i) for i in ok]
    # AUC via rank statistic
    allv = sorted(f_ + o_)
    rk = {v: k for k, v in enumerate(allv)}
    auc = sum(1 for a in f_ for b in o_ if a < b) / (len(f_) * len(o_))
    print(f"  {field:15s} failures {St.median(f_):.3f} vs ok {St.median(o_):.3f}"
          f"   AUC(low conf -> fail) {auc:.3f}")
