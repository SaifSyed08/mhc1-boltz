"""Localise the failure, and get the matched control.

7DYN P4: CA 0.481, CB 0.887, P 2.359. Backbone fine, phosphate bad. Two questions:

 A. Is the excess in chi1/chi2, and is the predicted chi distribution CLUSTERED
    at a wrong value (a wrong rotamer prior -- fixable) or SCATTERED (no signal)?
    chi1 = N-CA-CB-OG, chi2 = CA-CB-OG-P.

 B. THE MATCHED CONTROL. Ordinary P4 residues also have side chains. If their
    DISTAL side-chain atom is also ~2.4 A off, then even the side-chain failure
    is positional and nothing is phospho-specific. If ordinary distal atoms are
    much better, the phosphate failure is real and specific.
"""
import math, pathlib, statistics as st, glob
import gemmi
def polymer(path):
    s=gemmi.read_structure(str(path)); s.setup_entities(); s.remove_alternative_conformations()
    pep=None;mhc=None
    for ch in s[0]:
        rs=[r for r in ch if r.name!='HOH']
        if len(rs)<5: continue
        if 8<=len(rs)<=15 and (pep is None or len(rs)<len(pep)): pep=rs
        if len(rs)>150 and (mhc is None or len(rs)>len(mhc)): mhc=rs
    return pep,mhc
def at(r,n):
    b=None
    for a in r:
        if a.name==n and (b is None or a.occ>b.occ): b=a
    return b
def tor(*p): return math.degrees(gemmi.calculate_dihedral(*p))
def circ(v):
    s=sum(math.sin(math.radians(x)) for x in v); c=sum(math.cos(math.radians(x)) for x in v)
    n=len(v); R=math.hypot(s,c)/n
    return math.degrees(math.atan2(s/n,c/n)), R
def mard(R): return math.degrees(math.sqrt(max(0,-2*math.log(R)))) if R>0 else float('nan')
def dang(a,b): return (a-b+180)%360-180

# ---------- A. chi angles at 7DYN P4 ----------
truth,_ = polymer('data/7dyn.cif'); P4=3
def chis(res):
    N,CA,CB,OG,P = (at(res,x) for x in ('N','CA','CB','OG','P'))
    if None in (N,CA,CB,OG): return None,None
    c1 = tor(N.pos,CA.pos,CB.pos,OG.pos)
    c2 = tor(CA.pos,CB.pos,OG.pos,P.pos) if P is not None else None
    return c1,c2
tc1,tc2 = chis(truth[P4])
print('7DYN P4 CRYSTAL   chi1 %7.1f   chi2 %7.1f' % (tc1,tc2))
files=[f for f in sorted(glob.glob('runs/prune_bigN/**/*.pdb',recursive=True)) if 'input' not in f.lower()]
pc1=[];pc2=[]
for f in files[:200]:
    try:
        pep,_=polymer(f)
        if not pep or len(pep)!=len(truth): continue
        a,b=chis(pep[P4])
        if a is not None: pc1.append(a)
        if b is not None: pc2.append(b)
    except Exception: continue
for lab,v,tv in (('chi1',pc1,tc1),('chi2',pc2,tc2)):
    if not v: print('  %s: no data' % lab); continue
    m,R=circ(v); err=[abs(dang(x,tv)) for x in v]
    print('  %s PREDICTED n=%3d  centre %7.1f  R=%.3f (Mardia sd %5.1f)   |err| median %5.1f' % (
        lab,len(v),m,R,mard(R),st.median(err)))
    print('        -> %s' % ('CLUSTERED at a wrong value (wrong rotamer prior: fixable)'
                             if R>0.8 else 'SCATTERED (little/no signal for this torsion)'))
    print('        signed offset of centre from crystal: %+.1f deg' % dang(m,tv))

# ---------- B. matched control: ordinary P4 distal side-chain atom ----------
DISTAL={'ARG':'CZ','LYS':'NZ','GLU':'CD','GLN':'CD','ASP':'CG','ASN':'CG','MET':'CE',
        'LEU':'CG','ILE':'CD1','VAL':'CB','PHE':'CZ','TYR':'OH','TRP':'CH2','HIS':'NE2',
        'SER':'OG','THR':'OG1','CYS':'SG','PRO':'CG','ALA':'CB','GLY':'CA'}
ROOT=pathlib.Path('runs/eval_val99/bon_coords_s1/structures')
dist_err=[]; ca_err=[]; names={}
for sd in sorted(ROOT.iterdir()):
    tf=sd/'truth.cif'
    if not tf.exists(): continue
    try:
        tp,tm=polymer(tf)
    except Exception: continue
    if not tp or len(tp)!=9: continue
    rn=tp[P4].name; dn=DISTAL.get(rn)
    if not dn: continue
    td=at(tp[P4],dn); tca=[at(x,'CA') for x in tp]
    if td is None or any(x is None for x in tca): continue
    de=[];ce=[]
    for sf in sorted(glob.glob(str(sd/'sample*.cif'))):
        try:
            pp,_=polymer(sf)
            if not pp or len(pp)!=9: continue
            pca=[at(x,'CA') for x in pp]
            if any(x is None for x in pca): continue
            tr=gemmi.superpose_positions([x.pos for x in tca],[x.pos for x in pca]).transform
            sd_=at(pp[P4],dn)
            if sd_ is None: continue
            q=tr.apply(sd_.pos)
            de.append(math.dist([q.x,q.y,q.z],[td.pos.x,td.pos.y,td.pos.z]))
            q2=tr.apply(pca[P4].pos)
            ce.append(math.dist([q2.x,q2.y,q2.z],[tca[P4].pos.x,tca[P4].pos.y,tca[P4].pos.z]))
        except Exception: continue
    if de:
        dist_err.append(st.mean(de)); ca_err.append(st.mean(ce)); names[rn]=names.get(rn,0)+1
print('\n=== B. ORDINARY P4: distal side-chain atom vs CA (same frame) ===')
print('  structures: %d   residue types: %s' % (len(dist_err), dict(sorted(names.items(), key=lambda x:-x[1]))))
if dist_err:
    print('  CA     error median %.3f' % st.median(ca_err))
    print('  DISTAL error median %.3f' % st.median(dist_err))
    print('  ordinary excess (distal - CA): %.3f A' % (st.median(dist_err)-st.median(ca_err)))
    print('\n  7DYN   excess (P - CA)       : 1.878 A')
    print('  -> if 7DYN excess >> ordinary excess, the phosphate failure IS specific')
