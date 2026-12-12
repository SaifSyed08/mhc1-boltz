#!/usr/bin/env python3
"""Is the chi1 over-opening a 7DYN quirk, or does the model do it everywhere?

Measures the N...OG distance of the phospho residue in every validation record
that carries one, from the Boltz-1 EVAL dumps -- a different code path and a
different model from the Protenix restraint runs where the effect was found.

TWO GUARDS, both of which fire in practice and must not be removed.

 1. ATOM NAMES. The eval dump carries no names, only coordinates. They are
    recovered from data/processed/structures/<id>.npz BY INDEX, and the names
    there are the `ref_atom_name_chars` encoding -- four ints per name, each
    ord(c)-32, NOT a string. Reading them as strings yields '[46 0 0 0]'.
 2. THE INDEX MAPPING IS NOT ALWAYS VALID. The eval dump has FEWER atoms than
    the processed structure for 4 of the 7 phospho records, so index mapping is
    simply wrong for those and the script REFUSES them rather than reporting a
    number. This is why STATUS.md recorded this route as blocked; it is open
    only for the records where the counts match.

BIJECTIVITY IS CHECKED FRAME-INVARIANTLY. The dumped `true` sits in a different
frame from the structure npz -- a raw coordinate diff gives ~19 A, which is a
rigid transform and not a mismatch, and reading it as one would have thrown
away three valid records. Internal pairwise distances are compared instead,
which a rigid transform preserves. Where the mapping holds it is exact: max
internal-distance difference 0.0000 A over 300 random pairs.

CROSS-CHECK THAT THE MAPPING IS RIGHT: the crystal N...OG values this script
reads out of the dump (7CIR 3.048, 7CIS 2.865, 7DYN 2.622) match, to three
decimals, the values measured independently from the deposited CIFs by
scripts/score_restraint_v2.py's parser. Two parsers, two files, same numbers.

Usage:  python3 scripts/score_chi1_multirecord.py [eval_run_name]
Run on the CLUSTER, in .venv-ls6; the eval dumps are not on the Mac.
"""
import numpy as np, os, glob, statistics as st, sys
B='/work/11751/saifsyed/ls6/mhc1-boltz'
PH=('7cir','7cis','7dyn','7rzj','7s7f','7s8a','7s8e')
RUN=sys.argv[1] if len(sys.argv)>1 else 'epr_pre_b'

def dihe(a,b,c,d):
    b0,b1,b2=a-b,c-b,d-c; b1=b1/np.linalg.norm(b1)
    v=b0-np.dot(b0,b1)*b1; w=b2-np.dot(b2,b1)*b1
    return float(np.degrees(np.arctan2(np.dot(np.cross(b1,v),w),np.dot(v,w))))

print('MULTI-RECORD TEST OF THE chi1 FINDING, run=%s'%RUN)
print('Atom names recovered from data/processed/structures/<id>.npz by INDEX,')
print('which is only valid if the eval dump is the same atom list in the same')
print('order. Verified per record below as max|true-coords| over resolved atoms.')
print()
print('  %-6s %6s %7s %9s | %9s %9s %9s'%('rec','natom','bijec','xtal N-OG','pred N-OG','delta','n_samp'))
rows=[]
for rid in PH:
    f=f'{B}/runs/eval_val99/{RUN}/structures/{rid}/coords.npz'
    sf=f'{B}/data/processed/structures/{rid}.npz'
    if not (os.path.exists(f) and os.path.exists(sf)): print('  %-6s missing'%rid); continue
    z=np.load(f,allow_pickle=True); s=np.load(sf,allow_pickle=True)
    at=s['atoms']; res=s['residues']
    if len(at)!=z['true'].shape[0]:
        print('  %-6s ATOM COUNT MISMATCH %d vs %d -- refusing'%(rid,len(at),z['true'].shape[0])); continue
    # Bijectivity, FRAME-INVARIANT. The dumped `true` is in a different frame
    # from the structure npz (a raw coordinate diff gives ~19 A, which is a
    # rigid transform, not a mismatch). So compare INTERNAL DISTANCES, which a
    # rigid transform preserves: if the atom lists correspond, every pairwise
    # distance must agree. 300 random resolved pairs.
    rs=z['resolved']
    idx=np.where(rs)[0]
    rng=np.random.default_rng(0)
    i1=rng.choice(idx,300); i2=rng.choice(idx,300)
    da=np.linalg.norm(z['true'][i1]-z['true'][i2],axis=1)
    db=np.linalg.norm(s['coords']['coords'][i1]-s['coords']['coords'][i2],axis=1)
    bij=float(np.abs(da-db).max())
    if bij > 0.01:
        print('  %-6s BIJECTIVITY FAILS: max internal-distance diff %.3f A '
              '-- the atom lists do NOT correspond, refusing'%(rid,bij)); continue
    # find the SEP/TPO/PTR residue(s)
    names=[n.decode() if isinstance(n,bytes) else str(n) for n in res['name']]
    # atom names are the ref_atom_name_chars encoding: 4 ints, each ord(c)-32
    def dec(v):
        try: return ''.join(chr(int(c)+32) for c in v if int(c)).strip()
        except Exception: return str(v)
    anames=[dec(n) for n in at['name']]
    tgt=[i for i,n in enumerate(names) if n in ('SEP','TPO','PTR')]
    if not tgt: print('  %-6s no phospho residue'%rid); continue
    i=tgt[0]
    a0,an=int(res['atom_idx'][i]),int(res['atom_num'][i])
    sub=anames[a0:a0+an]
    if 'N' not in sub or 'OG' not in sub:
        print('  %-6s SEP lacks N/OG in dump (%s)'%(rid,sub)); continue
    iN,iOG=a0+sub.index('N'), a0+sub.index('OG')
    if not (rs[iN] and rs[iOG]): print('  %-6s N or OG unresolved'%rid); continue
    xt=float(np.linalg.norm(z['true'][iN]-z['true'][iOG]))
    pr=[float(np.linalg.norm(p[iN]-p[iOG])) for p in z['pred']]
    rows.append((rid,xt,st.mean(pr),len(pr)))
    print('  %-6s %6d %7.4f %9.3f | %9.3f %+9.3f %9d'%(rid,len(at),bij,xt,st.mean(pr),st.mean(pr)-xt,len(pr)))
print()
if rows:
    d=[m-x for _,x,m,_ in rows]
    print('  crystal N...OG range : %.3f - %.3f'%(min(x for _,x,_,_ in rows),max(x for _,x,_,_ in rows)))
    print('  predicted N...OG rng : %.3f - %.3f'%(min(m for _,_,m,_ in rows),max(m for _,_,m,_ in rows)))
    print('  OVER-OPENING: mean %+.3f A, %d of %d records positive'%(st.mean(d),sum(1 for v in d if v>0),len(d)))
