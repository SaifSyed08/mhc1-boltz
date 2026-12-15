"""Corrected: root-mean-square error, the quantity for which
MSE = bias^2 + variance holds exactly, and the quantity Saif's Jensen bound refers to."""
import sys, numpy as np
sys.path.insert(0,"scripts")
import score_state_contrast as S
# Arms are selectable now: --seeds <id>[,<id>...] runs the four-seed sweep arms instead of
# the three original ones, so the PRIMARY endpoint can be computed on new seeds without
# editing the file (and without the edit-then-forget that leaves two versions of a number).
ARMS={"s08":("bp_r0","bp_r2"),"s15":("rep_resid_w2_s20261215_w0","rep_resid_w2_s20261215_w2"),
      "s16":("rep_resid_w2_s20261216_w0","rep_resid_w2_s20261216_w2")}
if "--seeds" in sys.argv:
    ids=sys.argv[sys.argv.index("--seeds")+1].split(",")
    ARMS={f"s{i[-2:]}":(f"sweep_s{i}_w0",f"sweep_s{i}_w2") for i in ids}
PAIRS=[("7ciq","7cir"),("7ciq","7dyn"),("4nny","4nnx"),("7s8f","7s8a"),("7s7e","7s7f")]
if "--pairs" in sys.argv:
    PAIRS=[tuple(x.split(":")) for x in sys.argv[sys.argv.index("--pairs")+1].split(",")]
if "--arm" in sys.argv:
    # A single arm, named NOT path-qualified: this file prefixes runs/eval_val99/ itself, so
    # passing a path double-prefixes it (the first version of this flag did, and the row
    # vanished as a bare SKIP until the handler was made to say why). Used for a fine-tuned
    # checkpoint, which has no guided/unguided pair -- there the comparison is against the
    # zero-motion baseline and against the other arms, not within one directory.
    _a=sys.argv[sys.argv.index("--arm")+1].rstrip("/").split("/")[-1]
    ARMS={_a:(_a,_a)}
def disp(arm,a,b):
    ra,rb=S.Rec(a,arm),S.Rec(b,arm)
    for r in (ra,rb):
        ok,msg=r.order_ok()
        if not ok: raise RuntimeError(msg)
    ga,gb=ra.groove_map(),rb.groove_map(); sg=sorted(set(ga)&set(gb))
    GA=np.array([ga[k] for k in sg]); GB=np.array([gb[k] for k in sg])
    ref=ra.true[GA]; TB=S.kabsch(rb.true[GB],ref)
    pa,pb=S.peptide_map(ra),S.peptide_map(rb); sp=sorted(set(pa)&set(pb))
    PA=np.array([pa[k] for k in sp]); PB=np.array([pb[k] for k in sp])
    xa=ra.true[PA]; xb=TB(rb.true[PB]); d=xb-xa
    n=min(len(ra.pred),len(rb.pred))
    A=np.stack([S.kabsch(ra.pred[k][GA],ref)(ra.pred[k][PA]) for k in range(n)])
    B=np.stack([S.kabsch(rb.pred[k][GB],ref)(rb.pred[k][PB]) for k in range(n)])
    return B-A,d,len(sp)
print("%-11s%-5s%-5s%8s%9s%9s%9s%9s%9s%9s" % ("pair","seed","arm","|dp|","RMSE","bias","sd","par","orth","check"))
res={}
for a,b in PAIRS:
    for sd,(a0,a2) in ARMS.items():
        try:
            dp0,d,npos=disp("runs/eval_val99/"+a0,a,b); dp2,_,_=disp("runs/eval_val99/"+a2,a,b)
        except Exception as e:
            # Say WHY. A bare SKIP is the fail-open this project keeps finding: a row that
            # silently vanishes reads as "nothing to report" rather than "could not read".
            print("%-11s%-5s SKIP  %s: %s"%(a+"/"+b,sd,type(e).__name__,str(e)[:90])); continue
        n=min(len(dp0),len(dp2)); dp0,dp2=dp0[:n],dp2[:n]
        u=d/np.linalg.norm(d); sq=np.sqrt(npos)
        for nm,dp in (("zero",np.zeros_like(dp0)),("w0",dp0),("w2",dp2)):
            e=dp-d
            mse=float((e**2).sum((1,2)).mean()/npos); rmse=np.sqrt(mse)
            mdp=dp.mean(0); bias2=float(((mdp-d)**2).sum()/npos)
            var=float(((dp-mdp)**2).sum((1,2)).mean()/npos)
            par=np.array([float((e[k]*u).sum())/sq for k in range(n)])
            parr=np.sqrt(float((par**2).mean()))
            orth=np.sqrt(max(mse-float((par**2).mean()),0))
            res[(a,b,sd,nm)]=(rmse,np.sqrt(bias2),np.sqrt(var),parr,orth,
                              float(np.sqrt((dp**2).sum((1,2))/npos).mean()))
            print("%-11s%-5s%-5s%8.3f%9.3f%9.3f%9.3f%9.3f%9.3f%9.4f" % (
                a+"/"+b if nm=="zero" else "", sd if nm=="zero" else "", nm,
                res[(a,b,sd,nm)][5],rmse,np.sqrt(bias2),np.sqrt(var),parr,orth,
                rmse-np.sqrt(bias2+var)))
print()
print("'check' is RMSE - sqrt(bias^2+var); it must be 0 -- the decomposition identity.")
print()
print("VERSUS PREDICTING NO MOTION (root-mean-square error, A)")
print("%-11s%-5s%11s%11s%11s%9s%9s" % ("pair","seed","zero","w0","w2","w0 vs 0","w2 vs 0"))
for a,b in PAIRS:
    for sd in ARMS:
        if (a,b,sd,"zero") not in res: continue
        z,w0,w2=res[(a,b,sd,"zero")][0],res[(a,b,sd,"w0")][0],res[(a,b,sd,"w2")][0]
        f=lambda v: "WORSE" if v>z else "better"
        print("%-11s%-5s%11.3f%11.3f%11.3f%9s%9s" % (a+"/"+b,sd,z,w0,w2,f(w0),f(w2)))
