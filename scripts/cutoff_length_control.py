"""Is the post-cutoff gap a CUTOFF effect or a PEPTIDE-LENGTH effect?

The post-cutoff stratum contains 4-, 5-, 6-, 16- and 20-mers, which are almost
absent before the cutoff. If pretrained's collapse is driven by those, the
"does not transfer past its cutoff" claim is a length artifact. Restricting both
strata to canonical 8-10mers is the control.
"""
import glob, json, random, statistics as st, pathlib, sys
sys.path.insert(0,"scripts")
CUT="2021-09-30"; NBOOT=10000; random.seed(20261209)
meta=json.loads(pathlib.Path("data/rcsb_meta.json").read_text())
sel =json.loads(pathlib.Path("data/chain_selection.json").read_text())
from leakage_strata import canon_peptide, load_meta
m2,c2=load_meta()
def dep(r):
    a=(meta.get(r.upper()) or {}).get("rcsb_accession_info") or {}
    d=a.get("deposit_date") or a.get("initial_release_date"); return d[:10] if d else None
def plen(r):
    e=sel.get(r.upper()); return len(e["peptide_seq"]) if e else None
def rows(tag):
    o={}
    for f in sorted(glob.glob(f"runs/eval_val99/{tag}/val_peptide_rank*.jsonl")):
        for l in open(f):
            if l.strip():
                d=json.loads(l)
                if not d.get("sanity") and d.get("pep_rmsd") is not None:
                    o[d["record_id"]]=st.fmean(d["pep_rmsd"])
    return o
def ci(byp):
    keys=list(byp); out=[]
    for _ in range(NBOOT):
        pick=[byp[k] for k in (random.choice(keys) for _ in keys)]
        out.append(st.median([st.fmean(v) for v in pick]))
    out.sort(); return out[int(.025*NBOOT)], out[int(.975*NBOOT)]

for label,ft,pre in (("MSA-ENABLED  abrupt_last_d1 vs pretrained","abrupt_last_d1","pretrained"),
                     ("MATCHED      abrupt_mr vs pre_mr","abrupt_mr","pre_mr")):
    F,P=rows(ft),rows(pre); sh=sorted(set(F)&set(P))
    print("="*86); print(f" {label}"); print("="*86)
    for restrict,rname in ((False,"ALL lengths"),(True,"8-10mers ONLY")):
        print(f"\n  -- {rname} --")
        print(f"  {'stratum':<16} {'n':>3} {'pre':>8} {'ft':>8} {'diff':>9} {'rel':>8}  clustered CI")
        for sname,test in (("PRE-cutoff", lambda r:(dep(r) or '9')<=CUT),
                           ("POST-cutoff",lambda r:(dep(r) or '9')>CUT)):
            ks=[k for k in sh if test(k) and (not restrict or (plen(k) or 0) in (8,9,10))]
            if len(ks)<4: print(f"  {sname:<16} {len(ks):>3}  too few"); continue
            pm,fm=st.median([P[k] for k in ks]),st.median([F[k] for k in ks])
            byp={}
            for k in ks: byp.setdefault(canon_peptide(k,m2,c2) or k,[]).append(F[k]-P[k])
            lo,hi=ci(byp)
            excl="*excl 0*" if (hi<0 or lo>0) else "contains 0"
            print(f"  {sname:<16} {len(ks):>3} {pm:>8.3f} {fm:>8.3f} {fm-pm:>+9.3f} "
                  f"{100*(fm-pm)/pm:>7.1f}%  [{lo:+.3f}, {hi:+.3f}] {excl}")
