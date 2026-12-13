"""THE DECISIVE CONTROL: position-4 phosphosites vs position-4 ORDINARY residues.

All 11 non-pre-Pro phosphosites are at peptide position 4, so the earlier
comparison (P4 vs other positions) was confounded with position in the groove --
P4 is the solvent-exposed central bulge and is known to be the most variable
position. If ordinary P4 residues in non-phospho pMHC-I are ALSO displaced from
PPII, the phospho claim collapses into "position 4 is variable". If they sit near
PPII like other residues, the phospho effect is real.

Controls: 160 non-phospho pMHC-I structures with 9-mer peptides at <=2.0 A.
Both arms restricted to NOT pre-proline, so the effect modifier is held.
"""
import math, pathlib, statistics as st, random, urllib.request, gzip, io, sys
import gemmi
PPII=(-75.0,145.0); PHOS={'SEP','TPO','PTR'}
CACHE=pathlib.Path('/tmp/cif'); CACHE.mkdir(exist_ok=True)

def fetch(pid):
    f=CACHE/('%s.cif'%pid)
    if f.exists(): return f
    url='https://files.rcsb.org/download/%s.cif.gz'%pid
    r=urllib.request.Request(url, headers={'User-Agent':'structure-census/1.0'})
    raw=urllib.request.urlopen(r,timeout=60).read()
    f.write_bytes(gzip.decompress(raw))
    return f
def A(res,n):
    b=None
    for a in res:
        if a.name==n and (b is None or a.occ>b.occ): b=a
    return b
def pp(p,r,n):
    C0,N,CA,Cc,N1=A(p,'C'),A(r,'N'),A(r,'CA'),A(r,'C'),A(n,'N')
    if None in (C0,N,CA,Cc,N1): return None
    t=lambda *x: math.degrees(gemmi.calculate_dihedral(*x))
    return (t(C0.pos,N.pos,CA.pos,Cc.pos), t(N.pos,CA.pos,Cc.pos,N1.pos))
def ad(p,q): return math.hypot((p[0]-q[0]+180)%360-180,(p[1]-q[1]+180)%360-180)
def circ(v):
    s=sum(math.sin(math.radians(x)) for x in v); c=sum(math.cos(math.radians(x)) for x in v)
    n=len(v); R=math.hypot(s,c)/n
    return math.degrees(math.atan2(s/n,c/n)), R

def pos4(pid):
    """(phi,psi,resname,prepro,peptide_seq) at peptide position 4, or None."""
    try: s=gemmi.read_structure(str(fetch(pid)))
    except Exception: return None
    s.setup_entities(); s.remove_alternative_conformations()
    best=None
    for ch in s[0]:
        rs=[r for r in ch if r.name!='HOH']
        if len(rs)!=9: continue
        aa=sum(1 for r in rs if gemmi.find_tabulated_residue(r.name)
               and gemmi.find_tabulated_residue(r.name).is_amino_acid())
        if aa < 8: continue
        v=pp(rs[2],rs[3],rs[4])
        if not v: continue
        seq=gemmi.one_letter_code([r.name for r in rs]).upper()
        cand=(v[0],v[1],rs[3].name,rs[4].name=='PRO',seq)
        if best is None: best=cand
    return best

ctrl_ids=[x for x in open('/tmp/ctrl_ids.txt').read().split() if x]
rows=[]; fails=0
for i,pid in enumerate(ctrl_ids):
    r=pos4(pid)
    if r is None: fails+=1; continue
    rows.append((pid,)+r)
print('control structures parsed: %d  (failed/skipped %d)' % (len(rows), fails))

# one entry per UNIQUE PEPTIDE SEQUENCE -- many of these are the same epitope
byseq={}
for pid,phi,psi,rn,prp,seq in rows:
    byseq.setdefault(seq,[]).append((pid,phi,psi,rn,prp))
print('unique control 9-mer sequences: %d' % len(byseq))

cnp=[]   # non-pre-Pro control P4, one per unique sequence
for seq,v in byseq.items():
    npv=[x for x in v if not x[4]]
    if not npv: continue
    d=st.mean([ad((x[1],x[2]),PPII) for x in npv])
    cnp.append((seq, d, npv[0][3]))
print('unique sequences with NON-pre-Pro P4: %d' % len(cnp))

PH = [('RRFSRSPIR',170.6),('RRFSRSPIRR',150.5),('KMDSFLDMQL',147.6),('REFSKEPEL',147.3),
      ('RTYSGPMNKVS',142.6),('YLDSGIHSGAS',130.9),('RQISQDVKL',91.8),('RQASIELPSM',83.0),
      ('RQASLSISV',76.6)]
ph=[d for _,d in PH]; ct=[d for _,d,_ in cnp]
print('\n=== POSITION-4 vs POSITION-4, both non-pre-Pro, clustered by peptide ===')
print('  PHOSPHO P4   n=%2d  median %6.1f  mean %6.1f  <=30deg %d/%d' % (
    len(ph), st.median(ph), st.mean(ph), sum(1 for x in ph if x<=30), len(ph)))
print('  ORDINARY P4  n=%2d  median %6.1f  mean %6.1f  <=30deg %d/%d (%.0f%%)' % (
    len(ct), st.median(ct), st.mean(ct), sum(1 for x in ct if x<=30), len(ct),
    100*sum(1 for x in ct if x<=30)/len(ct)))
obs=st.mean(ph)-st.mean(ct)
pool=ph+ct; k=len(ph); random.seed(0); N=100000; h=0
for _ in range(N):
    random.shuffle(pool)
    if abs(st.mean(pool[:k])-st.mean(pool[k:]))>=abs(obs)-1e-12: h+=1
print('\n  difference %+.1f deg   permutation p = %.5f' % (obs,(h+1)/(N+1)))
mp,Rp=circ([x for x in ct]); 
cphi,Rphi=circ([st.mean([y[1] for y in byseq[s] if not y[4]]) for s,_,_ in cnp])
cpsi,Rpsi=circ([st.mean([y[2] for y in byseq[s] if not y[4]]) for s,_,_ in cnp])
print('  ordinary P4 centre: (%.1f, %.1f)  R=%.3f/%.3f  -> %.1f deg from PPII' % (
    cphi,cpsi,Rphi,Rpsi, ad((cphi,cpsi),PPII)))
print('  phospho P4 centre (from the 11 sites): (-95.4, +23.0) -> 123.7 deg from PPII')
mw=sorted(ct)
print('\n  ordinary P4 distance quantiles: p10 %.1f  median %.1f  p90 %.1f  max %.1f' % (
    mw[len(mw)//10], st.median(mw), mw[9*len(mw)//10], max(mw)))
above=sum(1 for x in ct if x>=min(ph))
print('  ordinary P4 at or beyond the LEAST displaced phosphosite (%.1f): %d/%d (%.0f%%)' % (
    min(ph), above, len(ct), 100*above/len(ct)))
