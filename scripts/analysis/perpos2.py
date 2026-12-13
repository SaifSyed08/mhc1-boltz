"""Which peptide position does the model get wrong, across 99 ordinary pMHC-I?

The census showed position 4 of the groove is conformationally free in crystals
(R_psi = 0.399 across 129 non-phospho 9-mers, psi spanning the circle) and that
phosphosites are NOT special -- ordinary P4 is just as displaced. So the real
question is whether the model's P4 failure is a pMHC-I-wide weakness that the
phosphopeptide work merely noticed. If P4 is both the most variable position in
crystals AND the worst-predicted, the n=1 phospho result describes a population.

Free: uses predicted coordinates already on disk (bon_coords_s1, 99 structures
x 20 samples + truth.cif). No GPU.
"""
import math, pathlib, statistics as st, glob, sys
import gemmi
ROOT = pathlib.Path('runs/eval_val99/bon_coords_s1/structures')

def chains(st_):
    st_.setup_entities(); st_.remove_alternative_conformations()
    m = st_[0]; pep = None; mhc = None
    for ch in m:
        rs = [r for r in ch if r.name != 'HOH']
        aa = [r for r in rs if gemmi.find_tabulated_residue(r.name)
              and gemmi.find_tabulated_residue(r.name).is_amino_acid()]
        if len(aa) < 5: continue
        if 8 <= len(aa) <= 15:
            if pep is None or len(aa) < len(pep): pep = aa
        if len(aa) > 150:
            if mhc is None or len(aa) > len(mhc): mhc = aa
    return pep, mhc

def ca(res):
    for a in res:
        if a.name == 'CA': return a
    return None

def fit(mob_mhc, ref_mhc):
    """Kabsch on MHC CA shared by sequence number."""
    rm = {r.seqid.num: (r.name, ca(r)) for r in ref_mhc}
    P = []; Q = []
    for r in mob_mhc:
        a = ca(r); nm_b = rm.get(r.seqid.num)
        if a is not None and nm_b is not None and nm_b[1] is not None and r.name == nm_b[0]:
            P.append(a.pos); Q.append(nm_b[1].pos)
    if len(P) < 50: return None, 0
    sp = gemmi.superpose_positions(Q, P)
    return sp.transform, len(P)   # SupResult has .transform; sp.apply() does not
                                  # exist and a bare except was swallowing the
                                  # AttributeError, so every structure counted as
                                  # 'used' while contributing zero measurements.

def tors(a,b,c,d): return math.degrees(gemmi.calculate_dihedral(a,b,c,d))
def A(res,n):
    best=None
    for a in res:
        if a.name==n and (best is None or a.occ>best.occ): best=a
    return best
def psi_of(rs, i):
    if not (0 <= i < len(rs)-1): return None
    N,CA,C,N1 = A(rs[i],'N'),A(rs[i],'CA'),A(rs[i],'C'),A(rs[i+1],'N')
    if None in (N,CA,C,N1): return None
    return tors(N.pos,CA.pos,C.pos,N1.pos)
def circR(v):
    s=sum(math.sin(math.radians(x)) for x in v); c=sum(math.cos(math.radians(x)) for x in v)
    return math.hypot(s,c)/len(v)

per_pos_err = {}     # (length, position) -> [errors]
nine_err = {}        # position -> [errors]  (9-mers only)
nine_psi = {}        # position -> [crystal psi]  (9-mers only)
done = 0; skipped = 0
for sd in sorted(ROOT.iterdir()):
    tf = sd/'truth.cif'
    if not tf.exists(): skipped += 1; continue
    try:
        tst = gemmi.read_structure(str(tf))
        tpep, tmhc = chains(tst)
        if not tpep or not tmhc: skipped += 1; continue
    except Exception: skipped += 1; continue
    L = len(tpep)
    if L == 9:
        for i in range(L):
            v = psi_of(tpep, i)
            if v is not None: nine_psi.setdefault(i+1, []).append(v)
    errs = {i: [] for i in range(L)}
    ns = 0
    for sf in sorted(glob.glob(str(sd/'sample*.cif'))):
        try:
            sst = gemmi.read_structure(sf)
            spep, smhc = chains(sst)
            if not spep or not smhc or len(spep) != L: continue
            sp, n = fit(smhc, tmhc)
            if sp is None: continue
            ns += 1
            for i in range(L):
                a = ca(spep[i]); b = ca(tpep[i])
                if a is None or b is None: continue
                p = sp.apply(a.pos)
                errs[i].append(math.dist([p.x,p.y,p.z],[b.pos.x,b.pos.y,b.pos.z]))
        except Exception as ex:
            print('  sample FAILED %s: %s' % (sf.split('/')[-1], ex)); continue
    if ns == 0: skipped += 1; continue
    assert any(errs[i] for i in range(L)), 'structure %s produced no measurements' % sd.name
    done += 1
    for i in range(L):
        if errs[i]:
            m = st.mean(errs[i])
            per_pos_err.setdefault((L, i+1), []).append(m)
            if L == 9: nine_err.setdefault(i+1, []).append(m)

print('structures used: %d   skipped: %d' % (done, skipped))
print('\n=== 9-MERS: per-position Ca error vs crystal psi variability ===')
print('%4s %6s %9s %9s   %7s %8s' % ('pos','n','mean err','median','R_psi','psi sd'))
rows=[]
for i in sorted(nine_err):
    e = nine_err[i]; ps = nine_psi.get(i, [])
    R = circR(ps) if len(ps) >= 5 else float('nan')
    sd = math.degrees(math.sqrt(max(0,-2*math.log(R)))) if R==R and R>0 else float('nan')
    rows.append((i, len(e), st.mean(e), st.median(e), R, sd))
    print('%4d %6d %9.3f %9.3f   %7.3f %8.1f' % rows[-1])
if rows:
    worst = max(rows, key=lambda r: r[2])
    print('\n  WORST position by mean Ca error: %d (%.3f A)' % (worst[0], worst[2]))
    freest = min((r for r in rows if r[4]==r[4]), key=lambda r: r[4])
    print('  MOST variable in crystals (lowest R_psi): position %d (R=%.3f)' % (freest[0], freest[4]))
    v=[(r[4], r[2]) for r in rows if r[4]==r[4]]
    if len(v) >= 4:
        mx=st.mean([a for a,_ in v]); my=st.mean([b for _,b in v])
        sxy=sum((a-mx)*(b-my) for a,b in v); sxx=sum((a-mx)**2 for a,_ in v); syy=sum((b-my)**2 for _,b in v)
        print('  Pearson r(R_psi, mean err) = %+.3f  (n=%d positions)' % (sxy/math.sqrt(sxx*syy) if sxx*syy>0 else float("nan"), len(v)))
        print('  (negative => the freer a position is in crystals, the worse it is predicted)')
print('\n=== ALL LENGTHS: mean Ca error by position ===')
for L in sorted({k[0] for k in per_pos_err}):
    ps = sorted(p for (l,p) in per_pos_err if l==L)
    if len(per_pos_err[(L,ps[0])]) < 3: continue
    s = '  len %-3d (n=%2d): ' % (L, len(per_pos_err[(L,ps[0])]))
    s += ' '.join('%d:%.2f' % (p, st.mean(per_pos_err[(L,p)])) for p in ps)
    print(s)

