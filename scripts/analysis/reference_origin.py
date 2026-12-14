"""IS THE UNMODIFIED PREDICTION THE RIGHT ORIGIN FOR CONTRAST GUIDANCE?

The guidance direction is delta = D_B - D_A. Writing e_A = D_A - xa and e_B = D_B - xb,

    delta = (xb - xa) + (e_B - e_A) = d_xtal + (e_B - e_A)                      [identity]

so the REFERENCE's own error e_A enters the guidance direction with a minus sign. The
design bets that e_A and e_B are correlated enough to cancel -- which is exactly what the
matched keyed noise is for. This measures whether that bet pays.

Two distinct operations, which the question rightly separates:
  (i)  COORDINATE TRANSLATION of the reference: delta -> delta - c. Already neutralised,
       because contrast_delta subtracts the mean over all shared atoms (remove_mean=1 in
       every arm). Quantified below as the translation share of e_A.
  (ii) CHANGING THE REFERENCE PREDICTION ITSELF: replacing D_A by something else. Tested
       with two substitutes -- the ensemble mean of A (NO target information, actionable)
       and crystal A (oracle upper bound, NOT usable).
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
    return A,B,ra.true[PA],TB(rb.true[PB]),len(sp)
def rms(v,n): return float(np.sqrt((v**2).sum()/n))
def cos(x,y):
    x,y=x.ravel(),y.ravel()
    return float(x@y)/(np.linalg.norm(x)*np.linalg.norm(y))

print("THE REFERENCE'S OWN ERROR, and whether it cancels against the guided record's")
print("%-12s%-5s%9s%9s%11s%14s%14s" % ("pair","seed","rms e_A","rms e_B","cos(eA,eB)","|eB-eA|","|d_xtal|"))
keep={}
for a,b in PAIRS:
    for sd,(a0,_) in ARMS.items():
        try: A,B,xa,xb,npos=geom("runs/eval_val99/"+a0,a,b)
        except Exception: continue
        eA=A-xa; eB=B-xb; d=xb-xa
        mA,mB=eA.mean(0),eB.mean(0)
        keep[(a,b,sd)]=(A,B,xa,xb,npos)
        print("%-12s%-5s%9.3f%9.3f%11.3f%14.3f%14.3f" % (a+"/"+b,sd,rms(mA,npos),rms(mB,npos),
              cos(mA,mB),rms(mB-mA,npos),rms(d,npos)))
print()
print("Values are on the ENSEMBLE MEAN error (the bias term, which dominates). cos(eA,eB) near 1")
print("means the two errors cancel in delta and D_A is a good origin; near 0 means D_A injects its")
print("own error into the guidance direction.")
print()
print("TRANSLATION vs SHAPE in the reference's error (operation (i) vs (ii))")
print("%-12s%-5s%12s%12s%14s" % ("pair","seed","|e_A|","translation","shape"))
for (a,b,sd),(A,B,xa,xb,npos) in keep.items():
    mA=(A-xa).mean(0); t=mA.mean(0)                      # global translation of the peptide
    print("%-12s%-5s%12.3f%12.3f%14.3f" % (a+"/"+b,sd,rms(mA,npos),
          rms(np.tile(t,(len(mA),1)),npos),rms(mA-t,npos)))
print()
print("A translation is ALREADY removed by remove_mean, so only the shape column can contaminate")
print("delta. If shape >> translation, no re-centring of the reference can help.")
print()
print("ALTERNATIVE ORIGINS: alignment of the implied direction with the true d_xtal")
print("%-12s%-5s%16s%16s%16s%16s" % ("pair","seed","cos: D_B-D_A","D_B-mean(D_A)","D_B-xa (ORACLE)","upper bound gain"))
for (a,b,sd),(A,B,xa,xb,npos) in keep.items():
    d=(xb-xa)
    mA=A.mean(0); mB=B.mean(0)
    c1=cos(mB-mA,d); c2=cos(mB-A.mean(0),d); c3=cos(mB-xa,d)
    print("%-12s%-5s%16.3f%16.3f%16.3f%16s" % (a+"/"+b,sd,c1,c2,c3,
          "%+.3f"%(c3-c1)))
print()
print("D_B - mean(D_A) uses NO target information (actionable). D_B - xa uses crystal A, which is")
print("experimental information about the UNMODIFIED member -- an oracle bound, not a method.")
print()
print("WOULD A PERFECT REFERENCE FIX THE DIRECTIONAL ERROR? per-sample cos with d_xtal")
print("%-12s%-5s%14s%16s%16s" % ("pair","seed","D_B-D_A","D_B-mean(D_A)","D_B-xa"))
for (a,b,sd),(A,B,xa,xb,npos) in keep.items():
    d=(xb-xa); mA=A.mean(0)
    c1=np.mean([cos(B[k]-A[k],d) for k in range(len(A))])
    c2=np.mean([cos(B[k]-mA,d)   for k in range(len(A))])
    c3=np.mean([cos(B[k]-xa,d)   for k in range(len(A))])
    print("%-12s%-5s%14.3f%16.3f%16.3f" % (a+"/"+b,sd,c1,c2,c3))
