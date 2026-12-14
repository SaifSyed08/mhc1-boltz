"""Does amplification from crystal A actually improve B-STATE ACCURACY? And the reverse:
with crystal B as reference, does correcting the UNMODIFIED prediction help?

A cosine measures direction only. Here the counterfactual structures are built and scored
against the crystal they are supposed to reach:
    from reference R:   P(alpha) = D_B + alpha*(D_B - R)  = (1+alpha) D_B - alpha R
    alpha = -1 returns R exactly; alpha = 0 returns the unguided prediction.
alpha* is fitted by least squares against the TRUE target, so every number below is an
ORACLE CEILING on that reference, not an achievable method.
"""
import sys, numpy as np
sys.path.insert(0,"scripts")
import score_state_contrast as S
ARMS={"s08":"bp_r0","s15":"rep_resid_w2_s20261215_w0","s16":"rep_resid_w2_s20261216_w0"}
PAIRS=[("7ciq","7cir"),("7ciq","7dyn"),("4nny","4nnx"),("7s8f","7s8a"),("7s7e","7s7f")]
def geom(arm,a,b):
    ra,rb=S.Rec(a,arm),S.Rec(b,arm)
    for r in (ra,rb):
        ok,m=r.order_ok()
        if not ok: raise RuntimeError(m)
    ga,gb=ra.groove_map(),rb.groove_map(); sg=sorted(set(ga)&set(gb))
    GA=np.array([ga[k] for k in sg]); GB=np.array([gb[k] for k in sg])
    ref=ra.true[GA]; TB=S.kabsch(rb.true[GB],ref)
    pa,pb=S.peptide_map(ra),S.peptide_map(rb); sp=sorted(set(pa)&set(pb))
    PA=np.array([pa[k] for k in sp]); PB=np.array([pb[k] for k in sp])
    n=min(len(ra.pred),len(rb.pred))
    A=np.stack([S.kabsch(ra.pred[k][GA],ref)(ra.pred[k][PA]) for k in range(n)])
    B=np.stack([S.kabsch(rb.pred[k][GB],ref)(rb.pred[k][PB]) for k in range(n)])
    return A,B,ra.true[PA],TB(rb.true[PB]),len(sp)
def rms(v,n): return float(np.sqrt((v**2).sum()/n))
def best_alpha(P,R,target,npos):
    """min_alpha || (P + alpha(P-R)) - target ||, on the ensemble mean."""
    g=(P-R).ravel(); r=(target-P).ravel()
    al=float(g@r)/float(g@g) if float(g@g)>1e-12 else 0.0
    return al, rms(P+al*(P-R)-target,npos)

print("WHICH STATE DOES THE MODEL ACTUALLY PREDICT BETTER? peptide-CA error vs own crystal (A)")
print("%-8s%-14s%-5s%12s%12s" % ("record","state","seed","ens-mean err","per-sample"))
seen=set()
for a,b in PAIRS:
    for sd,arm in ARMS.items():
        try: A,B,xa,xb,npos=geom("runs/eval_val99/"+arm,a,b)
        except Exception: continue
        for rid,P,x,lbl in ((a,A,xa,"unmodified"),(b,B,xb,"modified")):
            k=(rid,sd)
            if k in seen: continue
            seen.add(k)
            print("%-8s%-14s%-5s%12.3f%12.3f" % (rid,lbl,sd,rms(P.mean(0)-x,npos),
                  float(np.mean([rms(P[i]-x,npos) for i in range(len(P))]))))
print()
print("FORWARD: best achievable B-state accuracy from each reference (ORACLE alpha, ensemble mean)")
print("%-12s%-5s%11s%9s%11s%9s%11s%11s" % ("pair","seed","unguided","a* (D_A)","from D_A","a* (xa)","from xa","gain vs D_A"))
for a,b in PAIRS:
    for sd,arm in ARMS.items():
        try: A,B,xa,xb,npos=geom("runs/eval_val99/"+arm,a,b)
        except Exception: continue
        MB,MA=B.mean(0),A.mean(0)
        base=rms(MB-xb,npos)
        a1,e1=best_alpha(MB,MA,xb,npos)
        a2,e2=best_alpha(MB,xa,xb,npos)
        print("%-12s%-5s%11.3f%9.2f%11.3f%9.2f%11.3f%11s" % (a+"/"+b,sd,base,a1,e1,a2,e2,
              ("%+.3f"%(e1-e2)) if abs(e1-e2)>5e-4 else "~0"))
print()
print("REVERSE: can the UNMODIFIED prediction be corrected, using crystal B as reference?")
print("%-12s%-5s%11s%9s%11s%9s%11s" % ("pair","seed","unguided A","a* (D_B)","from D_B","a* (xb)","from xb"))
for a,b in PAIRS:
    for sd,arm in ARMS.items():
        try: A,B,xa,xb,npos=geom("runs/eval_val99/"+arm,a,b)
        except Exception: continue
        MB,MA=B.mean(0),A.mean(0)
        base=rms(MA-xa,npos)
        a1,e1=best_alpha(MA,MB,xa,npos)
        a2,e2=best_alpha(MA,xb,xa,npos)
        print("%-12s%-5s%11.3f%9.2f%11.3f%9.2f%11.3f" % (a+"/"+b,sd,base,a1,e1,a2,e2))
