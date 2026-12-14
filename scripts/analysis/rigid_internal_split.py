"""RIGID vs INTERNAL decomposition of the predicted and crystal displacements.

Audit defect 6: nothing distinguishes a rigid nudge of the peptide within the groove
from a genuine conformational change, and neither the plane nor the residue bands
constrain a rigid motion. The projection statistic cannot tell them apart.

For each sample: fit the rigid transform T minimising ||T(PA) - PB|| over peptide CA.
    dp_rigid    = T(PA) - PA      (translation + rotation of the peptide as a body)
    dp_internal = PB  - T(PA)     (shape change)
The crystal displacement is split the same way. Then the published projection is
split into the part contributed by each, since <dp,u> = <dp_rigid,u> + <dp_int,u>.
"""
import sys, numpy as np
sys.path.insert(0,"scripts")
import score_state_contrast as S
ARMS={"s08":("bp_r0","bp_r2"),"s15":("rep_resid_w2_s20261215_w0","rep_resid_w2_s20261215_w2"),
      "s16":("rep_resid_w2_s20261216_w0","rep_resid_w2_s20261216_w2")}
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
    xa=ra.true[PA]; xb=TB(rb.true[PB])
    n=min(len(ra.pred),len(rb.pred))
    A=np.stack([S.kabsch(ra.pred[k][GA],ref)(ra.pred[k][PA]) for k in range(n)])
    B=np.stack([S.kabsch(rb.pred[k][GB],ref)(rb.pred[k][PB]) for k in range(n)])
    return A,B,xa,xb,len(sp)
def split(P,Q):
    """Rigid part of the motion P->Q, and the internal residual."""
    T=S.kabsch(P,Q)           # maps P onto Q as rigidly as possible
    PR=T(P)
    return PR-P, Q-PR
print("CRYSTAL displacement, rigid vs internal (A, /sqrt(npos))")
print("%-12s%10s%10s%10s%12s" % ("pair","total","rigid","internal","rigid share"))
cry={}
for a,b in PAIRS:
    try: A,B,xa,xb,npos=geom("runs/eval_val99/"+ARMS["s15"][0],a,b)
    except Exception as e: print("%-12s SKIP"%(a+"/"+b)); continue
    dr,di=split(xa,xb); sq=np.sqrt(npos)
    tot=np.linalg.norm(xb-xa)/sq; r=np.linalg.norm(dr)/sq; i=np.linalg.norm(di)/sq
    cry[(a,b)]=(xa,xb,npos)
    print("%-12s%10.3f%10.3f%10.3f%11.0f%%" % (a+"/"+b,tot,r,i,100*r**2/(r**2+i**2)))
print()
print("PREDICTED displacement: how much of the published projection comes from RIGID motion?")
print("%-12s%-5s%-5s%10s%11s%11s%13s" % ("pair","seed","arm","proj","proj rigid","proj int","rigid share"))
for a,b in PAIRS:
    for sd,(a0,a2) in ARMS.items():
        for nm,arm in (("w0",a0),("w2",a2)):
            try: A,B,xa,xb,npos=geom("runs/eval_val99/"+arm,a,b)
            except Exception: continue
            u=(xb-xa)/np.linalg.norm(xb-xa); sq=np.sqrt(npos)
            pr=[];pi=[];pt=[]
            for k in range(len(A)):
                dr,di=split(A[k],B[k])
                pr.append(float((dr*u).sum())/sq); pi.append(float((di*u).sum())/sq)
                pt.append(float(((B[k]-A[k])*u).sum())/sq)
            pr,pi,pt=np.array(pr),np.array(pi),np.array(pt)
            print("%-12s%-5s%-5s%10.3f%11.3f%11.3f%12.0f%%" % (
                a+"/"+b if nm=="w0" else "", sd if nm=="w0" else "", nm,
                pt.mean(),pr.mean(),pi.mean(),100*pr.mean()/pt.mean() if abs(pt.mean())>1e-9 else float("nan")))
