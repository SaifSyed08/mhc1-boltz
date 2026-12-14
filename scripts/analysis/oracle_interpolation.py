"""ORACLE INTERPOLATION between the unguided and guided predicted displacements.

dp(alpha) = dp_w0 + alpha*(dp_w2 - dp_w0).  alpha* minimises ||dp(alpha) - d_xtal||^2:
    alpha* = <d - dp_w0, dp_w2 - dp_w0> / ||dp_w2 - dp_w0||^2
This USES the answer, so it is an upper bound on what ANY scalar rescaling of guidance
could achieve -- not a method. Reading:
    alpha* ~ 1 with large residual  -> error is SYSTEMATIC/DIRECTIONAL, not scale
    0 < alpha* < 1                  -> guidance OVERSHOOTS along a useful direction
    alpha* ~ 0                      -> guidance contributes nothing
    alpha* < 0                      -> guidance moves the WRONG WAY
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
    n=min(len(ra.pred),len(rb.pred))
    A=np.stack([S.kabsch(ra.pred[k][GA],ref)(ra.pred[k][PA]) for k in range(n)])
    B=np.stack([S.kabsch(rb.pred[k][GB],ref)(rb.pred[k][PB]) for k in range(n)])
    return B-A, TB(rb.true[PB])-ra.true[PA], len(sp)
def rms(v,npos): return float(np.sqrt((v**2).sum()/npos))
print("PER-SAMPLE oracle (alpha* fitted per sample, then averaged; MSE pooled over samples)")
print("%-12s%-5s%9s%9s%9s%11s%11s%11s%10s" % ("pair","seed","a* mean","a* sd","frac<1","RMSE w0","RMSE w2","RMSE a*","reduction"))
rows={}
for a,b in PAIRS:
    for sd,(a0,a2) in ARMS.items():
        try:
            d0,d,npos=geom("runs/eval_val99/"+a0,a,b); d2,_,_=geom("runs/eval_val99/"+a2,a,b)
        except Exception: print("%-12s%-5s SKIP"%(a+"/"+b,sd)); continue
        n=min(len(d0),len(d2)); d0,d2=d0[:n],d2[:n]
        al=[];m0=[];m2=[];ms=[]
        for k in range(n):
            g=(d2[k]-d0[k]).ravel(); r=(d-d0[k]).ravel()
            A=float(g@r)/float(g@g) if float(g@g)>1e-12 else 0.0
            al.append(A)
            m0.append(((d0[k]-d)**2).sum()/npos); m2.append(((d2[k]-d)**2).sum()/npos)
            ms.append(((d0[k]+A*(d2[k]-d0[k])-d)**2).sum()/npos)
        al=np.array(al); r0,r2,rs=np.sqrt(np.mean(m0)),np.sqrt(np.mean(m2)),np.sqrt(np.mean(ms))
        rows[(a,b,sd)]=(al,r0,r2,rs)
        print("%-12s%-5s%9.3f%9.3f%8.0f%%%11.3f%11.3f%11.3f%9.1f%%" % (
            a+"/"+b,sd,al.mean(),al.std(ddof=1),100*(al<1).mean(),r0,r2,rs,100*(1-rs/r0)))
print()
print("ENSEMBLE-MEAN oracle (alpha* on the mean displacement; this is the bias term)")
print("%-12s%-5s%10s%11s%11s%11s%10s%12s" % ("pair","seed","alpha*","bias w0","bias w2","bias a*","reduction","w2 vs w0"))
for a,b in PAIRS:
    for sd,(a0,a2) in ARMS.items():
        try:
            d0,d,npos=geom("runs/eval_val99/"+a0,a,b); d2,_,_=geom("runs/eval_val99/"+a2,a,b)
        except Exception: continue
        n=min(len(d0),len(d2)); M0,M2=d0[:n].mean(0),d2[:n].mean(0)
        g=(M2-M0).ravel(); r=(d-M0).ravel()
        A=float(g@r)/float(g@g) if float(g@g)>1e-12 else 0.0
        b0,b2,bs=rms(M0-d,npos),rms(M2-d,npos),rms(M0+A*(M2-M0)-d,npos)
        print("%-12s%-5s%10.3f%11.3f%11.3f%11.3f%9.1f%%%12s" % (
            a+"/"+b,sd,A,b0,b2,bs,100*(1-bs/b0),
            ("better %.3f"%(b0-b2)) if b2<b0 else ("WORSE %.3f"%(b2-b0))))
print()
print("OVERSHOOT vs DIRECTIONAL ERROR. cos between the guidance step (dp_w2-dp_w0) and the")
print("residual it should fix (d - dp_w0). cos~1: right direction, scale wrong (overshoot).")
print("cos~0: the step is orthogonal to what is needed -- rescaling cannot help.")
print("%-12s%-5s%12s%14s%16s" % ("pair","seed","cos (mean)","cos (ens mean)","a* x cos^2 share"))
for a,b in PAIRS:
    for sd,(a0,a2) in ARMS.items():
        try:
            d0,d,npos=geom("runs/eval_val99/"+a0,a,b); d2,_,_=geom("runs/eval_val99/"+a2,a,b)
        except Exception: continue
        n=min(len(d0),len(d2)); d0,d2=d0[:n],d2[:n]
        cs=[]
        for k in range(n):
            g=(d2[k]-d0[k]).ravel(); r=(d-d0[k]).ravel()
            cs.append(float(g@r)/(np.linalg.norm(g)*np.linalg.norm(r)))
        M0,M2=d0.mean(0),d2.mean(0)
        g=(M2-M0).ravel(); r=(d-M0).ravel()
        ce=float(g@r)/(np.linalg.norm(g)*np.linalg.norm(r))
        print("%-12s%-5s%12.3f%14.3f%15.1f%%" % (a+"/"+b,sd,float(np.mean(cs)),ce,100*ce**2))
