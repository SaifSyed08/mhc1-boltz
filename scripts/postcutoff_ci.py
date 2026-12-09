"""Clustered bootstrap CI on the post-cutoff stratum -- now the headline number."""
import glob, json, random, statistics as st, pathlib, sys
sys.path.insert(0, "scripts")
from leakage_strata import canon_peptide, load_meta
CUT="2021-09-30"; NBOOT=10000; random.seed(20261209)
meta, csel = load_meta()
def dep(r):
    a=(meta.get(r.upper()) or {}).get("rcsb_accession_info") or {}
    d=a.get("deposit_date") or a.get("initial_release_date"); return d[:10] if d else None
def rows(tag):
    o={}
    for f in sorted(glob.glob(f"runs/eval_val99/{tag}/val_peptide_rank*.jsonl")):
        for l in open(f):
            if l.strip():
                r=json.loads(l)
                if not r.get("sanity") and r.get("pep_rmsd") is not None:
                    o[r["record_id"]]=st.fmean(r["pep_rmsd"])
    return o
for label, ft, pre in (("MATCHED  abrupt_mr vs pre_mr","abrupt_mr","pre_mr"),
                       ("MATCHED  conf_abrupt1 vs conf_pre","conf_abrupt1","conf_pre"),
                       ("MSA-ENABLED  abrupt_last_d1 vs pretrained","abrupt_last_d1","pretrained")):
    F,P=rows(ft),rows(pre); sh=sorted(set(F)&set(P))
    post=[k for k in sh if (dep(k) or "9")>CUT]
    byp={}
    for k in post:
        p=canon_peptide(k, meta, csel) or k
        byp.setdefault(p,[]).append(F[k]-P[k])
    keys=list(byp)
    per=st.median([v for vs in byp.values() for v in vs])
    clus=st.median([st.fmean(v) for v in byp.values()])
    pool,cl=[],[]
    for _ in range(NBOOT):
        pick=[byp[k] for k in (random.choice(keys) for _ in keys)]
        pool.append(st.median([x for v in pick for x in v]))
        cl.append(st.median([st.fmean(v) for v in pick]))
    pool.sort(); cl.sort(); lo,hi=int(.025*NBOOT),int(.975*NBOOT)
    nb=sum(1 for k in post if F[k]<P[k])
    print(f"\n{label}")
    print(f"  n={len(post)} records / {len(keys)} peptides, fine-tune better on {nb}/{len(post)}")
    print(f"  per-record median {per:+.4f}  CI [{pool[lo]:+.4f}, {pool[hi]:+.4f}]"
          f"{'  *excl 0*' if pool[hi]<0 or pool[lo]>0 else '   contains 0'}")
    print(f"  clustered  median {clus:+.4f}  CI [{cl[lo]:+.4f}, {cl[hi]:+.4f}]"
          f"{'  *excl 0*' if cl[hi]<0 or cl[lo]>0 else '   contains 0'}")
