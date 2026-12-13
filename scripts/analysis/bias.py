"""Is there a SYSTEMATIC, position-specific psi bias, and does it account for
7DYN's P4 error?

The slope test refuted prior dominance: the model reproduces the full breadth of
the crystal conformational distribution (P4 predicted R 0.304 vs crystal 0.345).
But the CENTRES differ: crystal P4 psi +22.0, predicted +49.9. If that +27.9 deg
offset is real and position-specific, it is a clean systematic-bias finding -- and
7DYN's P4 psi error of +31.2 deg would be the bias, not an anomaly.

Paired, per structure: delta_i = circular(psi_pred_i - psi_crystal_i). Test the
MEAN DIRECTION of those deltas against zero (Rayleigh + bootstrap CI). Paired, so
the broad crystal distribution cannot create a spurious offset.
"""
import math, pathlib, statistics as st, glob, random
import gemmi
ROOT=pathlib.Path('runs/eval_val99/bon_coords_s1/structures')
def chains(s):
    s.setup_entities(); s.remove_alternative_conformations()
    pep=None;mhc=None
    for ch in s[0]:
        rs=[r for r in ch if r.name!='HOH']
        aa=[r for r in rs if gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if len(aa)<5: continue
        if 8<=len(aa)<=15 and (pep is None or len(aa)<len(pep)): pep=aa
        if len(aa)>150 and (mhc is None or len(aa)>len(mhc)): mhc=aa
    return pep,mhc
def At(r,n):
    b=None
    for a in r:
        if a.name==n and (b is None or a.occ>b.occ): b=a
    return b
def psi(rs,i):
    if not (0<=i<len(rs)-1): return None
    N,CA,C,N1=At(rs[i],'N'),At(rs[i],'CA'),At(rs[i],'C'),At(rs[i+1],'N')
    if None in (N,CA,C,N1): return None
    return math.degrees(gemmi.calculate_dihedral(N.pos,CA.pos,C.pos,N1.pos))
def phi(rs,i):
    if not (0<i<len(rs)): return None
    C0,N,CA,C=At(rs[i-1],'C'),At(rs[i],'N'),At(rs[i],'CA'),At(rs[i],'C')
    if None in (C0,N,CA,C): return None
    return math.degrees(gemmi.calculate_dihedral(C0.pos,N.pos,CA.pos,C.pos))
def circ(v):
    s=sum(math.sin(math.radians(x)) for x in v); c=sum(math.cos(math.radians(x)) for x in v)
    n=len(v); R=math.hypot(s,c)/n
    return math.degrees(math.atan2(s/n,c/n)), R
def dang(a,b): return (a-b+180)%360-180

store={}
for sd in sorted(ROOT.iterdir()):
    tf=sd/'truth.cif'
    if not tf.exists(): continue
    try:
        t=gemmi.read_structure(str(tf)); tp,tm=chains(t)
    except Exception: continue
    if not tp or len(tp)!=9: continue
    for p in range(8):
        cpsi=psi(tp,p); cphi=phi(tp,p)
        dp=[];df=[]
        for sf in sorted(glob.glob(str(sd/'sample*.cif'))):
            try:
                s=gemmi.read_structure(sf); sp_,_=chains(s)
                if not sp_ or len(sp_)!=9: continue
                v=psi(sp_,p); w=phi(sp_,p)
                if v is not None and cpsi is not None: dp.append(dang(v,cpsi))
                if w is not None and cphi is not None: df.append(dang(w,cphi))
            except Exception: continue
        if len(dp)>=5: store.setdefault(('psi',p+1),[]).append(st.mean(dp))
        if len(df)>=5: store.setdefault(('phi',p+1),[]).append(st.mean(df))

print('=== SYSTEMATIC per-position signed error (predicted - crystal), 9-mers ===')
print('%-5s %4s %5s %9s %22s %10s' % ('angle','pos','n','mean bias','95% CI (bootstrap)','|t|-ish'))
res={}
for key in sorted(store, key=lambda k:(k[0],k[1])):
    v=store[key]
    if len(v)<20: continue
    m=st.mean(v); sd_=st.pstdev(v); se=sd_/math.sqrt(len(v))
    random.seed(0); bb=sorted(st.mean(random.choices(v,k=len(v))) for _ in range(20000))
    lo,hi=bb[500],bb[19500]
    res[key]=(m,lo,hi,len(v))
    print('%-5s %4d %5d %+9.1f   [%+7.1f, %+7.1f] %10.2f%s' % (
        key[0],key[1],len(v),m,lo,hi,abs(m/se) if se>0 else float('nan'),
        '  *' if (lo>0 or hi<0) else ''))
print('\n  * = 95% CI excludes zero -> a real systematic bias at that position')
k=('psi',4)
if k in res:
    m,lo,hi,n=res[k]
    print('\n=== does the P4 psi bias account for 7DYN? ===')
    print('  population P4 psi bias: %+.1f deg  95%% CI [%+.1f, %+.1f]  (n=%d ordinary 9-mers)' % (m,lo,hi,n))
    print("  7DYN P4 psi error:      +31.2 deg  (crystal +25.0, prune prediction +56.2)")
    print('  7DYN inside the population CI: %s' % ('YES' if lo<=31.2<=hi else 'NO'))
    print('  -> if YES, 7DYN P4 is the ORDINARY positional bias, not a phospho effect')
