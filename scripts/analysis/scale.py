"""Saif's question: if 7DYN's P4 error is "usual", why do ordinary peptides show
so much less error?

Two things to settle before answering:
 1. VALIDATE THE PIPELINE. My per-position Ca errors were computed after MHC
    superposition whose own rmsd ranges 0.77-4.54 A, so they are inflated and may
    not be on the same scale as the project's headline pepCa 0.728/0.744 A. If my
    pipeline cannot reproduce that headline, the per-position table means nothing.
    Compute whole-peptide Ca RMSD per record under BOTH conventions and compare.
 2. IS THE CENTRE HIDDEN BY AVERAGING? The headline is one number over all 9
    positions. If P1-P3 are ~0.7 and P4-P6 are ~1.5-1.9, then ordinary peptides
    DO have large central error and the apparent discrepancy is an artefact of
    averaging over well-predicted anchors.
"""
import math, pathlib, statistics as st, glob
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
def ca(r):
    for a in r:
        if a.name=='CA': return a

per_mhc={i:[] for i in range(9)}     # positions, MHC-frame
per_pep={i:[] for i in range(9)}     # positions, peptide-optimal frame
whole_mhc=[]; whole_pep=[]
for sd in sorted(ROOT.iterdir()):
    tf=sd/'truth.cif'
    if not tf.exists(): continue
    try:
        t=gemmi.read_structure(str(tf)); tp,tm=chains(t)
    except Exception: continue
    if not tp or not tm or len(tp)!=9: continue
    rm={r.seqid.num:(r.name,ca(r)) for r in tm}
    rec_m=[]; rec_p=[]; pm={i:[] for i in range(9)}; pp={i:[] for i in range(9)}
    for sf in sorted(glob.glob(str(sd/'sample*.cif'))):
        try:
            s=gemmi.read_structure(sf); sp_,sm=chains(s)
            if not sp_ or not sm or len(sp_)!=9: continue
            # --- MHC frame
            P=[];Q=[]
            for r in sm:
                a=ca(r); nb=rm.get(r.seqid.num)
                if a is not None and nb is not None and nb[1] is not None and r.name==nb[0]:
                    P.append(a.pos); Q.append(nb[1].pos)
            if len(P)<50: continue
            trM=gemmi.superpose_positions(Q,P).transform
            # --- peptide-optimal frame (what a pepCa RMSD normally reports)
            pa=[ca(x) for x in sp_]; ta=[ca(x) for x in tp]
            if any(x is None for x in pa+ta): continue
            trP=gemmi.superpose_positions([x.pos for x in ta],[x.pos for x in pa]).transform
            dm=[];dp=[]
            for i in range(9):
                q=trM.apply(pa[i].pos); b=ta[i].pos
                em=math.dist([q.x,q.y,q.z],[b.x,b.y,b.z]); dm.append(em); pm[i].append(em)
                q2=trP.apply(pa[i].pos)
                ep=math.dist([q2.x,q2.y,q2.z],[b.x,b.y,b.z]); dp.append(ep); pp[i].append(ep)
            rec_m.append(math.sqrt(sum(x*x for x in dm)/9))
            rec_p.append(math.sqrt(sum(x*x for x in dp)/9))
        except Exception: continue
    if rec_m:
        whole_mhc.append(st.mean(rec_m)); whole_pep.append(st.mean(rec_p))
        for i in range(9):
            if pm[i]: per_mhc[i].append(st.mean(pm[i]))
            if pp[i]: per_pep[i].append(st.mean(pp[i]))

print('records: %d' % len(whole_mhc))
print('\n=== 1. PIPELINE VALIDATION: whole-peptide Ca RMSD ===')
print('  MHC-frame      median %.3f   mean %.3f' % (st.median(whole_mhc), st.mean(whole_mhc)))
print('  peptide-frame  median %.3f   mean %.3f' % (st.median(whole_pep), st.mean(whole_pep)))
print('  project headline (all 99, held-out 69): 0.744 / 0.728')
print('  -> whichever convention lands near 0.73 is the comparable one')

print('\n=== 2. PER-POSITION, BOTH FRAMES (medians across records) ===')
print('%4s %12s %14s' % ('pos','MHC-frame','peptide-frame'))
for i in range(9):
    a=per_mhc[i]; b=per_pep[i]
    if a and b: print('%4d %12.3f %14.3f' % (i+1, st.median(a), st.median(b)))
cen=[st.median(per_pep[i]) for i in (3,4,5) if per_pep[i]]
anc=[st.median(per_pep[i]) for i in (0,1,2,7,8) if per_pep[i]]
if cen and anc:
    print('\n  peptide-frame: centre P4-P6 median %.3f   anchors P1-3,P8-9 median %.3f' % (
        st.mean(cen), st.mean(anc)))
    print('  ratio centre/anchor = %.2fx' % (st.mean(cen)/st.mean(anc)))
    print('  -> if the headline is an average over all 9, the centre IS worse and')
    print('     a whole-peptide number hides it.')
