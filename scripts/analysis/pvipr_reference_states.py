#!/usr/bin/env python3
"""Experimental reference states for the pVIPR 2x3 factorial, from the deposits themselves.

Supersedes the 1ogt-altloc-A/B frame used by `pvipr_coverage.py`. That frame asked only
"nearer altloc A or altloc B of ONE unmodified B*2705 crystal", which is the wrong question
for the citrullinated records: Beltrami et al. 2008 (J Biol Chem 283:27189, PMID 18650441,
doi:10.1074/jbc.M802818200) report that mono-citrullinated pVIPR-U5 is presented by B*2705
and B*2709 in conformations that differ drastically from each other AND from the
non-citrullinated peptide in the same subtype. A two-way split defined on one unmodified
deposit cannot score that.

Subtypes are assigned from residue 116 in the deposit itself -- B*2705 Asp116, B*2709
His116 -- not from the paper, so the assignment is checkable here.

NOTE on gemmi altlocs: an ordinary atom carries altloc '\x00', which is TRUTHY in Python.
Treating it as a real label silently reduced a 276-CA heavy chain to the 5 residues holding
a genuine altloc A, and every groove fit was then refused for too few atoms. NOALT below is
why; the len(g)<250 assertion is so it cannot pass silently again.
"""
import sys, json, numpy as np, gemmi
CIF = sys.argv[1]
MIN_GROOVE, FIT_MAX = 100, 1.0
CELL = {  # (subtype, modification)
 "1ogt":("B*2705","unmod"),"5ib1":("B*2705","unmod"),"5ib2":("B*2705","unmod"),
 "5ib3":("B*2705","unmod"),"5ib4":("B*2705","unmod"),
 "1of2":("B*2709","unmod"),"5ib5":("B*2709","unmod"),
 "3b6s":("B*2705","mono"),"3b3i":("B*2709","mono"),
 "3dtx":("B*2705","di"),  "3hcv":("B*2709","di"),
 "5def":("other","unmod"),"5deg":("other","unmod")}
IDS=list(CELL)

def load(pid):
    st=gemmi.read_structure(f"{CIF}/{pid.upper()}.cif"); st.setup_entities(); return st[0]
def chains(m):
    h=p=None
    for ch in m:
        n=sum(1 for r in ch if r.find_atom("CA","*") is not None)
        if n>=250 and h is None: h=ch
        elif n==9 and p is None: p=ch
    return h,p
NOALT = ("", "\x00", " ")
def cas(ch,alt="A"):
    out={}
    for r in ch:
        pick=None
        for a in r:
            if a.name!="CA": continue
            al="A" if a.altloc in NOALT else a.altloc
            if al==alt: pick=a; break
            if pick is None and a.altloc in NOALT: pick=a
        if pick is not None: out[r.seqid.num]=np.array([pick.pos.x,pick.pos.y,pick.pos.z])
    return out
def kabsch(P,Q):
    pc,qc=P.mean(0),Q.mean(0); H=(P-pc).T@(Q-qc)
    U,S,Vt=np.linalg.svd(H); d=np.sign(np.linalg.det(Vt.T@U.T))
    R=Vt.T@np.diag([1,1,d])@U.T; return R,qc-R@pc
def rmsd(a,b): return float(np.sqrt(((a-b)**2).sum(1).mean()))

D={}
for pid in IDS:
    h,p=chains(load(pid)); g=cas(h)
    if len(g)<250: raise RuntimeError(f"{pid}: heavy chain gave only {len(g)} CA; altloc handling is wrong")
    D[pid]=(g,cas(p),cas(p,"B"))

ref="1ogt"; gref,pref,_=D[ref]
def align(pid):
    g,pa,pb=D[pid]
    k=sorted(set(g)&set(gref))
    if len(k)<MIN_GROOVE: return None,None,None
    R,t=kabsch(np.array([g[i] for i in k]),np.array([gref[i] for i in k]))
    fit=rmsd(np.array([R@g[i]+t for i in k]),np.array([gref[i] for i in k]))
    if fit>FIT_MAX: return None,None,fit
    ks=sorted(pa)
    A=np.array([R@pa[i]+t for i in ks])
    B=np.array([R@pb[i]+t for i in ks]) if set(pb)>=set(ks) else None
    return A,B,fit

AL={}
for pid in IDS:
    A,B,f=align(pid)
    if A is None: print(f"!! {pid} REFUSED fit={f}"); continue
    AL[pid]=(A,B,f)

print("pairwise peptide CA RMSD, altloc A, shared groove frame (A)")
print("        "+" ".join(f"{i:>6s}" for i in IDS))
for a in IDS:
    row=[]
    for b in IDS:
        row.append(f"{rmsd(AL[a][0],AL[b][0]):6.2f}" if a in AL and b in AL else "    --")
    lab=f"{a}/{CELL[a][1][:4]}"
    print(f"{lab:8s}"+" ".join(row))

print("\nwithin-crystal altloc separation (both conformers modelled):")
for pid in IDS:
    A,B,_=AL.get(pid,(None,None,None))
    if B is not None and rmsd(A,B)>0.1: print(f"  {pid} {CELL[pid]}  {rmsd(A,B):.3f} A")

print("\nKEY EXPERIMENTAL CONTRASTS (peptide CA RMSD, and per-residue max dev)")
def contrast(x,y,label):
    if x not in AL or y not in AL: print(f"  {label}: missing"); return
    a,b=AL[x][0],AL[y][0]; d=np.linalg.norm(a-b,axis=1)
    print(f"  {label:34s} {x}->{y}  rmsd {rmsd(a,b):5.2f}  maxdev {d.max():5.2f} @p{int(d.argmax())+1}")
contrast("1ogt","3b6s","B*2705 unmod -> mono-CIR")
contrast("1of2","3b3i","B*2709 unmod -> mono-CIR")
contrast("3b6s","3b3i","mono-CIR: 2705 vs 2709")
contrast("1ogt","3dtx","B*2705 unmod -> di-CIR")
contrast("1of2","3hcv","B*2709 unmod -> di-CIR")
contrast("3dtx","3hcv","di-CIR: 2705 vs 2709")
contrast("1ogt","1of2","unmod: 2705 vs 2709")


# ---- emit the reference states for the scorer -------------------------------
if len(sys.argv) > 2:
    # the groove reference the scorer aligns predictions onto, so it needs no CIFs
    out = {"groove_ref_1ogt": {str(k): [round(float(c),3) for c in v] for k,v in gref.items()},
           "source": "deposit coordinates, groove frame of 1ogt",
           "subtype_from": "heavy-chain residue 116 (ASP=B*2705, HIS=B*2709)",
           "citation": "Beltrami 2008 PMID 18650441 doi:10.1074/jbc.M802818200",
           "records": {}}
    for pid in IDS:
        if pid not in AL: continue
        A, B, f = AL[pid]
        out["records"][pid] = {
            "subtype": CELL[pid][0], "modification": CELL[pid][1],
            "groove_fit": round(f, 4),
            "altloc_A": [[round(float(c), 3) for c in r] for r in A],
            "altloc_B": ([[round(float(c), 3) for c in r] for r in B]
                         if B is not None and rmsd(A, B) > 0.1 else None),
            "altloc_sep": round(rmsd(A, B), 3) if B is not None else None,
        }
    json.dump(out, open(sys.argv[2], "w"), indent=1)
    print(f"\nwrote {sys.argv[2]}: {len(out['records'])} records, each with its OWN crystal")
