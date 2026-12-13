"""Was the MHC superposition uniformly good across the 58 nine-mers?

If some structures fit badly, the per-position peptide errors inflate and the
P4/P6 signal could be a superposition artefact. Report the distribution of fit
rmsd and how many CA were matched, and check whether fit quality correlates with
the P4 error.
"""
import math, pathlib, statistics as st, glob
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
rows=[]
for sd in sorted(ROOT.iterdir()):
    tf=sd/'truth.cif'
    if not tf.exists(): continue
    try:
        t=gemmi.read_structure(str(tf)); tp,tm=chains(t)
    except Exception: continue
    if not tp or not tm or len(tp)!=9: continue
    rm={r.seqid.num:(r.name,ca(r)) for r in tm}
    fits=[]; p4=[]
    for sf in sorted(glob.glob(str(sd/'sample*.cif')))[:20]:
        try:
            s=gemmi.read_structure(sf); sp_,sm=chains(s)
            if not sp_ or not sm or len(sp_)!=9: continue
            P=[];Q=[]
            for r in sm:
                a=ca(r); nb=rm.get(r.seqid.num)
                if a is not None and nb is not None and nb[1] is not None and r.name==nb[0]:
                    P.append(a.pos); Q.append(nb[1].pos)
            if len(P)<50: continue
            res=gemmi.superpose_positions(Q,P)
            fits.append((res.rmsd, len(P)))
            tr=res.transform
            a=ca(sp_[3]); b=ca(tp[3])
            if a is not None and b is not None:
                q=tr.apply(a.pos)
                p4.append(math.dist([q.x,q.y,q.z],[b.pos.x,b.pos.y,b.pos.z]))
        except Exception: continue
    if fits and p4:
        rows.append((sd.name, st.mean([f[0] for f in fits]), st.mean([f[1] for f in fits]), st.mean(p4)))
print('structures: %d' % len(rows))
f=[r[1] for r in rows]; n=[r[2] for r in rows]; e=[r[3] for r in rows]
print('MHC fit rmsd : median %.3f  p10 %.3f  p90 %.3f  max %.3f' % (
    st.median(f), sorted(f)[len(f)//10], sorted(f)[9*len(f)//10], max(f)))
print('CA matched   : median %.0f  min %.0f' % (st.median(n), min(n)))
print('P4 CA error  : median %.3f  mean %.3f' % (st.median(e), st.mean(e)))
ma=st.mean(f); mb=st.mean(e)
sxy=sum((x-ma)*(y-mb) for x,y in zip(f,e)); sxx=sum((x-ma)**2 for x in f); syy=sum((y-mb)**2 for y in e)
print('r(fit rmsd, P4 error) = %+.3f' % (sxy/math.sqrt(sxx*syy) if sxx*syy>0 else float('nan')))
worst=sorted(rows,key=lambda r:-r[1])[:5]
print('\nworst-fitting 5 structures (fit rmsd, CA matched, P4 err):')
for r in worst: print('  %-6s %.3f  %4.0f  %.3f' % (r[0],r[1],r[2],r[3]))
good=[r[3] for r in rows if r[1]<=st.median(f)]
bad=[r[3] for r in rows if r[1]>st.median(f)]
print('\nP4 error, well-fitting half  %.3f (n=%d)' % (st.mean(good),len(good)))
print('P4 error, worse-fitting half %.3f (n=%d)' % (st.mean(bad),len(bad)))
