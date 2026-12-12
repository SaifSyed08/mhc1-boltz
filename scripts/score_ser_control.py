"""IS THE N...OG OVER-OPENING SPECIFIC TO PHOSPHO-SERINE, OR DOES THE MODEL DO
IT TO EVERY SERINE?

This decides whether the defect is phospho chemistry or a generic chi1 prior.
The control is the strongest kind available: ORDINARY SER and THR in the SAME
RECORD, the same model, the same sample, the same frame. If plain Ser is right
and only SEP is wrong, the fix is chemistry-specific. If every Ser over-opens,
the chi1 prior itself is miscalibrated and phospho residues merely inherit it.

Guards carried over from score_chi1_multirecord.py, which they are copied from:
atom names are the ref_atom_name_chars encoding (4 ints, ord(c)-32); the index
mapping is refused on an atom-count mismatch; bijectivity is checked
FRAME-INVARIANTLY via internal pairwise distances.
"""
import numpy as np, os, statistics as st, sys
B='/work/11751/saifsyed/ls6/mhc1-boltz'
PH=('7cir','7cis','7dyn','7rzj','7s7f','7s8a','7s8e')
RUN=sys.argv[1] if len(sys.argv)>1 else 'epr_pre_b'

def dec(v):
    try: return ''.join(chr(int(c)+32) for c in v if int(c)).strip()
    except Exception: return str(v)

print(__doc__)
print('run = %s'%RUN)
print()
print('  %-6s %-22s %5s %10s %10s %9s'%('rec','residue class','n','xtal N-OG','pred N-OG','delta'))
agg={}; PER={}
for rid in PH:
    f=f'{B}/runs/eval_val99/{RUN}/structures/{rid}/coords.npz'
    sf=f'{B}/data/processed/structures/{rid}.npz'
    if not (os.path.exists(f) and os.path.exists(sf)): continue
    z=np.load(f,allow_pickle=True); s=np.load(sf,allow_pickle=True)
    at=s['atoms']; res=s['residues']
    if len(at)!=z['true'].shape[0]: continue
    rs=z['resolved']; idx=np.where(rs)[0]
    rng=np.random.default_rng(0); i1=rng.choice(idx,300); i2=rng.choice(idx,300)
    if float(np.abs(np.linalg.norm(z['true'][i1]-z['true'][i2],axis=1)
                   -np.linalg.norm(s['coords']['coords'][i1]-s['coords']['coords'][i2],axis=1)).max())>0.01:
        continue
    names=[n.decode() if isinstance(n,bytes) else str(n) for n in res['name']]
    anames=[dec(n) for n in at['name']]
    # SER uses OG; THR uses OG1. SEP uses OG. Measure the same 1-4 torsion span.
    CLS={'SEP':('phospho-SER (SEP)','OG'),'SER':('ordinary SER','OG'),
         'TPO':('phospho-THR (TPO)','OG1'),'THR':('ordinary THR','OG1')}
    for i,rn in enumerate(names):
        if rn not in CLS: continue
        lab,ox=CLS[rn]
        a0,an=int(res['atom_idx'][i]),int(res['atom_num'][i])
        sub=anames[a0:a0+an]
        if 'N' not in sub or ox not in sub: continue
        iN,iO=a0+sub.index('N'), a0+sub.index(ox)
        if not (rs[iN] and rs[iO]): continue
        xt=float(np.linalg.norm(z['true'][iN]-z['true'][iO]))
        if not (2.0 < xt < 4.0): continue   # reject anything not a sane 1-4 span
        pr=st.mean(float(np.linalg.norm(p[iN]-p[iO])) for p in z['pred'])
        agg.setdefault((rid,lab),[]).append((xt,pr))
        PER.setdefault(lab,[]).append((rid,int(res['res_idx'][i]) if 'res_idx' in res.dtype.names else i,xt,pr))
for (rid,lab),v in sorted(agg.items()):
    xs=[a for a,_ in v]; ps=[b for _,b in v]
    print('  %-6s %-22s %5d %10.3f %10.3f %+9.3f'%(rid,lab,len(v),st.mean(xs),st.mean(ps),st.mean(ps)-st.mean(xs)))
print()
print('  POOLED ACROSS RECORDS')
pool={}
for (rid,lab),v in agg.items(): pool.setdefault(lab,[]).extend(v)
for lab,v in sorted(pool.items()):
    d=[b-a for a,b in v]
    pos=sum(1 for x in d if x>0)
    print('  %-22s n=%-4d xtal %.3f  pred %.3f  delta %+.3f +-%.3f   %d/%d over-open'%(
        lab,len(v),st.mean(a for a,_ in v),st.mean(b for _,b in v),st.mean(d),
        st.pstdev(d) if len(d)>1 else 0.0,pos,len(d)))
print()
print('  EVERY PHOSPHO RESIDUE INDIVIDUALLY -- they are NOT equally wrong:')
for lab in ('phospho-SER (SEP)','phospho-THR (TPO)'):
    for rid,ri,xt,pr in sorted(PER.get(lab,[])):
        print('    %-6s %-18s res%-5s xtal %.3f  pred %.3f  %+.3f'%(rid,lab,ri,xt,pr,pr-xt))
print()
# permutation test: is SEP's over-opening larger than ordinary SER's?
import itertools, random
if 'ordinary SER' in pool and 'phospho-SER (SEP)' in pool:
    a=[b-x for x,b in pool['ordinary SER']]; b2=[b-x for x,b in pool['phospho-SER (SEP)']]
    obs=st.mean(b2)-st.mean(a); allv=a+b2; k=len(b2)
    rnd=random.Random(0); cnt=0; B=200000
    for _ in range(B):
        rnd.shuffle(allv)
        if st.mean(allv[:k])-st.mean(a+b2)+st.mean(a+b2)-st.mean(allv[k:]) >= obs: cnt+=1
    print('  permutation test, SEP vs ordinary SER in the same records:')
    print('    observed difference %+.3f A, two-group label shuffle, B=%d -> p = %.4f'%(obs,B,(cnt+1)/(B+1)))
    print('    n=%d SEP vs n=%d SER -- the SEP group is TINY, so this is suggestive, not established.'%(len(b2),len(a)))
print()
if 'ordinary SER' in pool and 'phospho-SER (SEP)' in pool:
    o=[b-a for a,b in pool['ordinary SER']]; q=[b-a for a,b in pool['phospho-SER (SEP)']]
    print('  SEP over-opens by %+.3f A; ordinary SER in the SAME records by %+.3f A.'%(st.mean(q),st.mean(o)))
    print('  -> %s'%('PHOSPHO-SPECIFIC: plain Ser is handled better, so the defect is the chemistry.'
                     if st.mean(q)-st.mean(o)>0.1 else
                     'GENERIC: the model over-opens Ser chi1 regardless of phosphorylation.'))
