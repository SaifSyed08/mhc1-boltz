"""Recompute the project's significance tests with PEPTIDE as the unit.

Every sign test in this project has treated the 99 records as independent. They
are not: 99 records are 70 distinct peptide sequences, and the held-out 69 are
51. RESULT_triage.md section 2 says the p-values are therefore optimistic and
should not be quoted as they stand. This is that recomputation.

Three record sets, nested, each stated with its own peptide count:
  all 99            99 records, 70 peptides   (includes subset30, the set
                                               checkpoints are selected on)
  held-out 69       69 records, 51 peptides   (records outside subset30)
  clean held-out    69 minus the records whose peptide ALSO occurs in subset30.
                                              The held-out split is by record,
                                              not by peptide, so 18 of the 69
                                              carry a peptide the selection saw.

Three tests per comparison:
  per-record sign test        the old, optimistic one, shown for contrast
  clustered sign test         one value per peptide = mean of that peptide's
                              per-record paired differences, then sign test on
                              peptides. This is the honest n.
  cluster bootstrap           resample PEPTIDES with replacement, 10000 times,
                              percentile CI on the paired median of the
                              (CORRECTED 2026-12-08: two intervals are now
                              computed, one per estimand, each printed beside
                              the estimate it describes. See tests().)
                              per-record differences. Handles cluster sizes
                              properly rather than collapsing them.

Pooling follows seed2_digest.py:63: a record's score under a checkpoint is the
mean over all samples of all its eval draws. Pretrained has one draw of 3; the
checkpoints have two draws of 3. The 6-vs-3 asymmetry is real and flagged in
RESULT_triage.md, so each comparison against pretrained is also run with the
checkpoint restricted to its first draw (3 vs 3).
"""
import json
import pathlib
import random
import statistics as St
from math import comb

# Portability: these were hardcoded to the Windows box, so this script could
# only ever run on one machine -- which is why its CIs were never rechecked.
# REPO defaults to the repo this file lives in; ROOT to the in-repo eval
# directory on LS6, falling back to the old pull location. Override either with
# an environment variable.
import os
REPO = pathlib.Path(os.environ.get("MHC1_REPO")
                    or pathlib.Path(__file__).resolve().parent.parent)
_root_env = os.environ.get("MHC1_EVAL_ROOT")
if _root_env:
    ROOT = pathlib.Path(_root_env)
elif (REPO / "runs/eval_val99").is_dir():
    ROOT = REPO / "runs/eval_val99"
else:
    ROOT = pathlib.Path.home() / "mhc1-eval-pull" / "eval_val99"
random.seed(20261130)
NBOOT = 10000

ann = json.loads((REPO / "data/annotated_entities.json").read_text())
chs = json.loads((REPO / "data/chain_selection.json").read_text())
SEQ, PEPLEN, CUR = {}, {}, {}
for rid_u, rec in ann.items():
    rid = rid_u.lower()
    for e in rec.get("entities", []):
        if e.get("role") == "PEPTIDE":
            PEPLEN[rid], SEQ[rid] = e.get("length"), e.get("seq") or ""
for rid_u, d in chs.items():
    keep = set(d.get("keep_chain_idx") or [])
    p = [c for c in d.get("chains", []) if c["idx"] in keep and c.get("mol_type") == "PROTEIN"]
    if p:
        CUR[rid_u.lower()] = min(p, key=lambda x: x["n_res"])["n_res"]
for rid in list(PEPLEN):
    w = CUR.get(rid)
    if w is None or PEPLEN[rid] == w:
        continue
    for e in ann.get(rid.upper(), {}).get("entities", []):
        if e.get("role") == "PEPTIDE" and e.get("length") == w:
            PEPLEN[rid], SEQ[rid] = w, e.get("seq") or SEQ.get(rid, "")
            break
# a phosphopeptide and its unmodified twin are ONE peptide
def pep(rid):
    return SEQ.get(rid, "").replace("X", "?")


SUB = set((REPO / "data/processed/subset30_ids.txt").read_text().split())


def rows(d):
    o = {}
    for f in (ROOT / d).glob("val_peptide_rank*.jsonl"):
        for line in f.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                if not r.get("sanity"):
                    o[r["record_id"]] = r
    return o


M = "pep_rmsd"
CK = {"abrupt run1": ("abrupt_last_d1", "abrupt_d1_r2"),
      "abrupt run2": ("abrupt_s2", "abrupt_s2_r2"),
      "b9 run1": ("b9_3e-4_last_d1", "b9_3e-4_d1_r2"),
      "b9 run2": ("b9_s2", "b9_s2_r2")}
PRE = rows("pretrained")
pre3 = {i: St.mean(r[M]) for i, r in PRE.items()}
P6, P3 = {}, {}
for t, (a, b) in CK.items():
    A, B = rows(a), rows(b)
    ids = [i for i in A if i in B]
    P6[t] = {i: St.mean(A[i][M] + B[i][M]) for i in ids}
    P3[t] = {i: St.mean(A[i][M]) for i in ids}

ALL = sorted(set.intersection(*[set(v) for v in P6.values()]) & set(pre3))
HELD = [i for i in ALL if i not in SUB]
sub_peps = {pep(i) for i in ALL if i in SUB}
CLEAN = [i for i in HELD if pep(i) not in sub_peps]
SETS = [("all 99", ALL), ("held-out 69", HELD), ("clean held-out", CLEAN)]
for name, S in SETS:
    print(f"{name:16s} {len(S):3d} records, {len({pep(i) for i in S}):3d} peptides")
print()


def p2(k, n):
    if n == 0:
        return 1.0
    o = comb(n, k)
    return min(1.0, sum(comb(n, i) for i in range(n + 1) if comb(n, i) <= o) / 2 ** n)


def tests(diff, ids):
    """diff[i] negative = first model better. Returns the three tests."""
    d = [diff[i] for i in ids]
    k = sum(1 for x in d if x < 0)
    per = (St.median(d), k, len(d), p2(k, len(d)))

    byp = {}
    for i in ids:
        byp.setdefault(pep(i), []).append(diff[i])
    cl = [St.mean(v) for v in byp.values()]
    kc = sum(1 for x in cl if x < 0)
    clus = (St.median(cl), kc, len(cl), p2(kc, len(cl)))

    # TWO intervals, because this function returns TWO point estimates and they
    # are different estimands. Getting this wrong produced two published wrong
    # conclusions in this repo (reports/RESULT_msa_enabled_baseline.md section 1c,
    # reports/RESULT_epr_family.md section 8), BOTH in the direction of
    # underselling a real result:
    #
    #   ci_pooled  bootstraps St.median over the POOLED per-record diffs of the
    #              resampled peptides. That is the cluster-bootstrap interval for
    #              the PER-RECORD median, i.e. for `per` above. Correct, and it
    #              is what this function used to return as the only CI.
    #   ci_clus    bootstraps St.median over the per-peptide MEANS. That is the
    #              interval for the CLUSTERED median, i.e. for `clus` above.
    #
    # The reports quote the CLUSTERED median -- it is the one that respects the
    # resampling unit -- so before this change every one of them paired a
    # clustered point estimate with a pooled-record interval. The pooled
    # interval is systematically NARROWER and sits closer to zero here, because
    # pooling restores the within-peptide pseudo-replication that clustering
    # exists to remove.
    keys = list(byp)
    pooled, clustered = [], []
    for _ in range(NBOOT):
        pick = [byp[k_] for k_ in (random.choice(keys) for _ in keys)]
        pooled.append(St.median([x for v in pick for x in v]))
        clustered.append(St.median([St.mean(v) for v in pick]))
    pooled.sort(); clustered.sort()
    lo, hi = int(.025 * NBOOT), int(.975 * NBOOT)
    ci_pooled = (pooled[lo], pooled[hi])
    ci_clus = (clustered[lo], clustered[hi])
    return per, clus, ci_pooled, ci_clus


def show(label, diff):
    print(f"--- {label}   (negative = first model better) ---")
    for name, S in SETS:
        per, clus, cip, cic = tests(diff, [i for i in S if i in diff])
        # Each interval is printed beside the estimate it actually describes.
        mark = lambda c: "" if c[0] < 0 < c[1] else " *excl 0*"
        print(f"  {name:15s} per-record {per[0]:+.3f} {per[1]:2d}/{per[2]:<2d} "
              f"p={per[3]:.4f} CI [{cip[0]:+.3f}, {cip[1]:+.3f}]{mark(cip)}"
              f"   | clustered {clus[0]:+.3f} {clus[1]:2d}/{clus[2]:<2d} "
              f"p={clus[3]:.4f} CI [{cic[0]:+.3f}, {cic[1]:+.3f}]{mark(cic)}")
    print()


print("=" * 118)
print("1. FINE-TUNED, QUERY-ONLY  vs  PRETRAINED WITH ITS FULL 2048-ROW MSA")
print("=" * 118)
for t in CK:
    show(f"{t} (6 samples) vs pretrained (3)", {i: P6[t][i] - pre3[i] for i in ALL})
for t in CK:
    show(f"{t} (3 samples, matched) vs pretrained (3)", {i: P3[t][i] - pre3[i] for i in ALL})

print("=" * 118)
print("2. ARM COMPARISON, abrupt vs b9, within each training run")
print("=" * 118)
show("abrupt run1 vs b9 run1", {i: P6["abrupt run1"][i] - P6["b9 run1"][i] for i in ALL})
show("abrupt run2 vs b9 run2", {i: P6["abrupt run2"][i] - P6["b9 run2"][i] for i in ALL})
