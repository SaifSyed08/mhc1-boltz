"""THE PRE-REGISTERED TEST, at n=58 instead of n=19.

Position held FIXED (P4, then P6), so the "central positions are far from the
anchors" confound cannot operate. Across 58 ordinary 9-mer pMHC-I structures:

  1. SPREAD TEST. Crystal psi at P4 has R=0.345 -- nearly the whole circle. What
     is R of the PREDICTED psi at P4? If the model's predictions are much more
     concentrated than reality, it is imposing a prior rather than reading the
     sequence. This is within-position and needs no regression.
  2. SLOPE TEST (pre-registered). Does predicted psi track crystal psi? Slope ~0
     = prior dominance; ~1 = the model gets it. Circular, so measured as the
     slope of sin/cos components and as a circular-circular correlation.
  3. Does per-structure error grow with how far that structure's crystal P4 sits
     from the predicted-population centre?

Free: coordinates already on disk.
"""
import math, pathlib, statistics as st, glob, random
import gemmi
ROOT=pathlib.Path('runs/eval_val99/bon_coords_s1/structures')
def chains(s):
    s.setup_entities(); s.remove_alternative_conformations()
    pep=None; mhc=None
    for ch in s[0]:
        rs=[r for r in ch if r.name!='HOH']
        aa=[r for r in rs if gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if len(aa)<5: continue
        if 8<=len(aa)<=15 and (pep is None or len(aa)<len(pep)): pep=aa
        if len(aa)>150 and (mhc is None or len(aa)>len(mhc)): mhc=aa
    return pep,mhc
def ca(r):
    for a in r:
        if a.name=='CA': return a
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
def circ(v):
    s=sum(math.sin(math.radians(x)) for x in v); c=sum(math.cos(math.radians(x)) for x in v)
    n=len(v); R=math.hypot(s,c)/n
    return math.degrees(math.atan2(s/n,c/n)), R
def mard(R): return math.degrees(math.sqrt(max(0,-2*math.log(R)))) if R>0 else float('nan')
def dang(a,b): return (a-b+180)%360-180

POS=[3,5]   # 0-based -> peptide positions 4 and 6
data={p:[] for p in POS}
for sd in sorted(ROOT.iterdir()):
    tf=sd/'truth.cif'
    if not tf.exists(): continue
    try:
        t=gemmi.read_structure(str(tf)); tp,tm=chains(t)
    except Exception: continue
    if not tp or not tm or len(tp)!=9: continue
    for p in POS:
        cv=psi(tp,p)
        if cv is None: continue
        preds=[]
        for sf in sorted(glob.glob(str(sd/'sample*.cif'))):
            try:
                s=gemmi.read_structure(sf); sp_,sm=chains(s)
                if not sp_ or len(sp_)!=9: continue
                v=psi(sp_,p)
                if v is not None: preds.append(v)
            except Exception: continue
        if len(preds)>=5:
            m,R=circ(preds)
            data[p].append((sd.name,cv,m,R,len(preds)))

for p in POS:
    d=data[p]; lab=p+1
    if len(d)<10: print('position %d: only %d structures' % (lab,len(d))); continue
    cry=[x[1] for x in d]; prd=[x[2] for x in d]
    mc,Rc=circ(cry); mp,Rp=circ(prd)
    print('\n================ PEPTIDE POSITION %d  (n=%d structures) ================' % (lab,len(d)))
    print('  CRYSTAL   psi: centre %7.1f   R = %.3f   Mardia sd %5.1f' % (mc,Rc,mard(Rc)))
    print('  PREDICTED psi: centre %7.1f   R = %.3f   Mardia sd %5.1f' % (mp,Rp,mard(Rp)))
    print('  --> the model produces a %.1fx %s distribution than reality' % (
        (mard(Rc)/mard(Rp)) if mard(Rp)>0 else float('nan'),
        'NARROWER' if Rp>Rc else 'BROADER'))
    # 2. circular-circular correlation + component slopes
    sc=[math.sin(math.radians(x)) for x in cry]; cc=[math.cos(math.radians(x)) for x in cry]
    sp2=[math.sin(math.radians(x)) for x in prd]; cp=[math.cos(math.radians(x)) for x in prd]
    def pear(a,b):
        ma=st.mean(a); mb=st.mean(b)
        sxy=sum((x-ma)*(y-mb) for x,y in zip(a,b)); sxx=sum((x-ma)**2 for x in a); syy=sum((y-mb)**2 for y in b)
        return sxy/math.sqrt(sxx*syy) if sxx*syy>0 else float('nan'), (sxy/sxx if sxx>0 else float('nan'))
    rs_,bs=pear(sc,sp2); rc_,bc=pear(cc,cp)
    print('  SLOPE TEST  sin: r=%+.3f slope=%+.3f   cos: r=%+.3f slope=%+.3f' % (rs_,bs,rc_,bc))
    # bootstrap CI on the mean of the two component slopes
    random.seed(0); bb=[]
    for _ in range(20000):
        idx=[random.randrange(len(d)) for _ in range(len(d))]
        a=[sc[i] for i in idx]; b=[sp2[i] for i in idx]; c2=[cc[i] for i in idx]; e=[cp[i] for i in idx]
        _,s1=pear(a,b); _,s2=pear(c2,e)
        if s1==s1 and s2==s2: bb.append((s1+s2)/2)
    bb.sort(); mslope=(bs+bc)/2
    print('  mean component slope %+.3f   95%% CI [%+.3f, %+.3f]' % (mslope, bb[len(bb)//40], bb[-len(bb)//40]))
    print('  pre-registered: hypothesis SURVIVES if CI excludes 0.5, FALSIFIED if it includes 1.0')
    verdict = 'PRIOR DOMINANCE' if bb[-len(bb)//40] < 0.5 else ('FALSIFIED' if bb[len(bb)//40] <= 1.0 <= bb[-len(bb)//40] else 'AMBIGUOUS')
    print('  VERDICT: %s' % verdict)
    err=[abs(dang(x[2],x[1])) for x in d]
    print('  |psi_pred - psi_crystal|: median %5.1f  mean %5.1f  >60deg in %d/%d' % (
        st.median(err), st.mean(err), sum(1 for x in err if x>60), len(err)))
    far=[abs(dang(x[1],mp)) for x in d]
    r3,_=pear(far,err)
    print('  r(distance of crystal from PREDICTED centre, psi error) = %+.3f' % r3)
