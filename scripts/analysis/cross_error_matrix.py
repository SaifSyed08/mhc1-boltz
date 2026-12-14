"""THE CROSS-ERROR MATRIX. At alpha=-1 the reverse scan showed D_B predicts crystal A
better (1.264 A) than D_A does (1.620 A). If that holds generally the model's two
predictions are displaced toward each other's targets, which is a training-signal
statement and directly shapes a differential fine-tune's loss. Tested on every pair."""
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
print("CROSS-ERROR MATRIX (A), ensemble means. Rows: which prediction. Cols: which crystal.")
print("'swap' = does the WRONG-state prediction fit a crystal better than the right-state one?")
print("%-12s%-5s%11s%11s%11s%11s%16s%16s" % ("pair","seed","D_A->xa","D_B->xa","D_A->xb","D_B->xb","xa better by","xb better by"))
for a,b in PAIRS:
    for sd,arm in ARMS.items():
        try: A,B,xa,xb,npos=geom("runs/eval_val99/"+arm,a,b)
        except Exception: continue
        P,R=A.mean(0),B.mean(0)
        e_aa,e_ba=rms(P-xa,npos),rms(R-xa,npos)
        e_ab,e_bb=rms(P-xb,npos),rms(R-xb,npos)
        t1="SWAPPED %+.3f"%(e_aa-e_ba) if e_ba<e_aa else "correct %+.3f"%(e_aa-e_ba)
        t2="SWAPPED %+.3f"%(e_bb-e_ab) if e_ab<e_bb else "correct %+.3f"%(e_bb-e_ab)
        print("%-12s%-5s%11.3f%11.3f%11.3f%11.3f%16s%16s" % (a+"/"+b,sd,e_aa,e_ba,e_ab,e_bb,t1,t2))
print()
print("'SWAPPED' in the xa column means D_B is closer to crystal A than D_A is.")
print("'SWAPPED' in the xb column means D_A is closer to crystal B than D_B is.")
print()
print("CONTEXT: how far apart are the two crystals, and the two predictions?")
print("%-12s%-5s%14s%16s%14s" % ("pair","seed","|xa-xb|","|D_A-D_B|","ratio"))
for a,b in PAIRS:
    for sd,arm in ARMS.items():
        try: A,B,xa,xb,npos=geom("runs/eval_val99/"+arm,a,b)
        except Exception: continue
        dx=rms(xa-xb,npos); dp=rms(A.mean(0)-B.mean(0),npos)
        print("%-12s%-5s%14.3f%16.3f%14.2f" % (a+"/"+b,sd,dx,dp,dp/dx))
