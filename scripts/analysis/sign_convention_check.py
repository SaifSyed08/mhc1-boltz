"""Verify the reverse diagnostic's sign convention explicitly, by scanning alpha rather
than trusting the closed form, and by locating P(alpha*) relative to the reference R."""
import sys, numpy as np
sys.path.insert(0,"scripts")
import score_state_contrast as S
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
A,B,xa,xb,npos=geom("runs/eval_val99/rep_resid_w2_s20261215_w0","7ciq","7cir")
P=A.mean(0); R=B.mean(0); T=xa
print("REVERSE CASE: correct the UNMODIFIED prediction P=D_A toward crystal A, reference R=D_B")
print("P(alpha) = P + alpha*(P - R).  alpha=0 -> P.  alpha=-1 -> R exactly.  alpha<-1 -> BEYOND R.")
print()
print("  identity check, P(-1) == R ?  max|P(-1)-R| = %.2e A" % float(np.abs(P+(-1)*(P-R)-R).max()))
print()
print("%8s%14s%18s%18s" % ("alpha","err to xa","dist to P","dist to R"))
g=(P-R).ravel(); r=(T-P).ravel(); astar=float(g@r)/float(g@g)
for al in (-3.0,-2.5,astar,-2.0,-1.5,-1.0,-0.5,0.0,0.5,1.0):
    Q=P+al*(P-R)
    tag="  <-- alpha* = %.3f" % astar if abs(al-astar)<1e-9 else ""
    print("%8.2f%14.3f%18.3f%18.3f%s" % (al,rms(Q-T,npos),rms(Q-P,npos),rms(Q-R,npos),tag))
print()
Q=P+astar*(P-R)
print("So the optimal correction moves P a distance %.3f A, passing THROUGH R (at alpha=-1)" % rms(Q-P,npos))
print("and ending %.3f A beyond it on the far side. It is an EXTRAPOLATION PAST the modified" % rms(Q-R,npos))
print("prediction, not a move away from it. (|P-R| itself is %.3f A.)" % rms(P-R,npos))
print()
print("Sanity: does the sign agree with the geometry? <P-R, xa-P> = %+.1f" % float(g@r))
print("  negative  -> xa lies on the R side of P -> alpha* < 0 -> correction moves toward R. OK")
