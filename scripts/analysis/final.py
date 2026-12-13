"""Two last things to make the answer defensible.

 1. Where does 7DYN's phosphorus error (2.359 A) sit in the DISTRIBUTION of
    ordinary P4 distal side-chain errors? The medians (2.359 vs 2.154) are close,
    so a percentile is the honest statement, not a ratio.
 2. Is "chi1 confidently placed at the canonical rotamer while the crystal is
    off-rotamer" a PHOSPHO-specific failure or a general one? Measure, for every
    ordinary P4 residue with a chi1, the predicted chi1 clustering (R) and its
    signed offset from crystal. If ordinary chi1 is also tight and also offset,
    the mechanism is general and the phosphate is just a longer lever arm.
"""
import math, pathlib, statistics as st, glob
import gemmi
def polymer(p):
    s=gemmi.read_structure(str(p)); s.setup_entities(); s.remove_alternative_conformations()
    pep=None
    for ch in s[0]:
        rs=[r for r in ch if r.name!='HOH']
        if 8<=len(rs)<=15 and (pep is None or len(rs)<len(pep)): pep=rs
    return pep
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
def dang(a,b): return (a-b+180)%360-180
CHI1={'ARG':'CG','LYS':'CG','GLU':'CG','GLN':'CG','ASP':'CG','ASN':'CG','MET':'CG',
      'LEU':'CG','ILE':'CG1','PHE':'CG','TYR':'CG','TRP':'CG','HIS':'CG','SER':'OG',
      'THR':'OG1','CYS':'SG','PRO':'CG','VAL':'CG1'}
DISTAL={'ARG':'CZ','LYS':'NZ','GLU':'CD','GLN':'CD','ASP':'CG','ASN':'CG','MET':'CE',
        'LEU':'CG','ILE':'CD1','VAL':'CB','PHE':'CZ','TYR':'OH','TRP':'CH2','HIS':'NE2',
        'SER':'OG','THR':'OG1','CYS':'SG','PRO':'CG','ALA':'CB','GLY':'CA'}
ROOT=pathlib.Path('runs/eval_val99/bon_coords_s1/structures'); P4=3
rows=[]
for sd in sorted(ROOT.iterdir()):
    tf=sd/'truth.cif'
    if not tf.exists(): continue
    try: tp=polymer(tf)
    except Exception: continue
    if not tp or len(tp)!=9: continue
    rn=tp[P4].name
    tca=[at(x,'CA') for x in tp]
    if any(x is None for x in tca): continue
    dn=DISTAL.get(rn); c1n=CHI1.get(rn)
    td=at(tp[P4],dn) if dn else None
    tN,tCA,tCB=at(tp[P4],'N'),at(tp[P4],'CA'),at(tp[P4],'CB')
    tg=at(tp[P4],c1n) if c1n else None
    tchi1 = tor(tN.pos,tCA.pos,tCB.pos,tg.pos) if None not in (tN,tCA,tCB,tg) else None
    de=[]; pchi=[]
    for sf in sorted(glob.glob(str(sd/'sample*.cif'))):
        try:
            pp=polymer(sf)
            if not pp or len(pp)!=9: continue
            pca=[at(x,'CA') for x in pp]
            if any(x is None for x in pca): continue
            tr=gemmi.superpose_positions([x.pos for x in tca],[x.pos for x in pca]).transform
            if td is not None:
                s_=at(pp[P4],dn)
                if s_ is not None:
                    q=tr.apply(s_.pos)
                    de.append(math.dist([q.x,q.y,q.z],[td.pos.x,td.pos.y,td.pos.z]))
            if tchi1 is not None:
                N,CA,CB=at(pp[P4],'N'),at(pp[P4],'CA'),at(pp[P4],'CB'); g=at(pp[P4],c1n)
                if None not in (N,CA,CB,g): pchi.append(tor(N.pos,CA.pos,CB.pos,g.pos))
        except Exception: continue
    if de:
        m,R = circ(pchi) if len(pchi)>=5 else (None,None)
        rows.append(dict(pdb=sd.name,res=rn,dist=st.mean(de),
                         chi_R=R, chi_off=(dang(m,tchi1) if m is not None and tchi1 is not None else None)))

d=[r['dist'] for r in rows]; d.sort()
SEVEN=2.359
pct=100*sum(1 for x in d if x<SEVEN)/len(d)
print('=== 1. where does 7DYN sit among ORDINARY P4 distal errors? ===')
print('  n=%d  min %.2f  p25 %.2f  median %.2f  p75 %.2f  max %.2f' % (
    len(d), d[0], d[len(d)//4], st.median(d), d[3*len(d)//4], d[-1]))
print("  7DYN phosphorus error 2.359 A -> %.0fth PERCENTILE of ordinary P4 distal atoms" % pct)
print('  -> %s' % ('inside the ordinary range; NOT a categorical phospho failure' if 10<pct<90
                   else 'outside the ordinary range'))
ch=[r for r in rows if r['chi_R'] is not None and r['chi_off'] is not None]
print('\n=== 2. is the chi1 failure GENERAL or phospho-specific? (n=%d) ===' % len(ch))
Rs=[r['chi_R'] for r in ch]; offs=[abs(r['chi_off']) for r in ch]
print('  ordinary P4 predicted chi1 clustering R: median %.3f   (tight if >0.8: %d/%d)' % (
    st.median(Rs), sum(1 for x in Rs if x>0.8), len(Rs)))
print('  ordinary P4 |chi1 offset from crystal| : median %.1f deg   >25 deg in %d/%d' % (
    st.median(offs), sum(1 for x in offs if x>25), len(offs)))
print('  7DYN  P4 chi1: R=0.969, offset +32.8 deg')
print('  -> %s' % ('SAME signature as ordinary residues: confident chi1, often wrong'
                   if st.median(Rs)>0.8 and st.median(offs)>15 else 'DIFFERENT from ordinary'))
print('\n  worst / best ordinary examples:')
for r in sorted(ch,key=lambda r:-abs(r['chi_off']))[:3]:
    print('    %-5s %-4s chi1 off %+6.1f  R %.3f  distal %.2f' % (r['pdb'],r['res'],r['chi_off'],r['chi_R'],r['dist']))
for r in sorted(ch,key=lambda r:abs(r['chi_off']))[:2]:
    print('    %-5s %-4s chi1 off %+6.1f  R %.3f  distal %.2f' % (r['pdb'],r['res'],r['chi_off'],r['chi_R'],r['dist']))
