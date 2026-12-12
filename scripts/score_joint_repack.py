#!/usr/bin/env python3
"""THE METHOD TEST: repack the receptor side chains AND the phosphate together,
using only the model's own output and a physical score. No crystal anywhere in
the selection path.

The oracle probe (rotamer_recover.py) showed that grafting the CRYSTAL's
receptor side chains moves the correct phosphate rotamer from rank ~3800 to
rank ~3 of 5184. That diagnoses the cause but is not a method, because it needs
the answer. This asks the method question instead:

    if the receptor's own side chains are REPACKED by the same physical score,
    does the phosphate follow them into the right place?

ALGORITHM: alternating optimization, the standard cheap repacking loop.
  1. holding the receptor fixed, pick the best (chi1, chi2) for the phosphate
  2. holding the phosphate fixed, repack each nearby ARG/LYS side chain
  3. repeat until nothing moves or ITER is reached
Energies are the same terms as rotamer_recover.py, with the phosphate's own
charge now acting on the arginines as well, which is the point of step 2.

WHAT IS USED: the model's receptor, the model's peptide backbone, the model's
CB. The crystal phosphorus is used ONLY to report error after the loop ends.
"""
import sys, glob, math, statistics as st
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import (read_atoms_cif, aa_residues, frame_ca, kabsch,
                                chains_of, PEP_LEN)

XTAL = '/Users/saifsyed08/work/structures/7dyn.cif'
R = '/Users/saifsyed08/work/ls6-pull/protenix_v2'
POS, BB = 4, {'name', 'N', 'CA', 'C', 'O', 'CB', 'OXT'}
PHOS_O = ('O1P', 'O2P', 'O3P', 'OP1', 'OP2', 'OP3')
STEP, ARGSTEP, ITER, RAD = 10.0, 40.0, 3, 9.0
ENV_R = 14.0   # only atoms this close to the site can matter; the rest are a
               # constant offset to every pose and only cost time
# chi axes past CB, as (axis_start, axis_end, atoms that move)
ARG_CHI = [('CB', 'CG', ('CD', 'NE', 'CZ', 'NH1', 'NH2')),
           ('CG', 'CD', ('NE', 'CZ', 'NH1', 'NH2')),
           ('CD', 'NE', ('CZ', 'NH1', 'NH2'))]
LYS_CHI = [('CB', 'CG', ('CD', 'CE', 'NZ')), ('CG', 'CD', ('CE', 'NZ')),
           ('CD', 'CE', ('NZ',))]
POSCH = {'ARG': ('NH1', 'NH2', 'NE'), 'LYS': ('NZ',), 'HIS': ('ND1', 'NE2')}
NEGCH = {'ASP': ('OD1', 'OD2'), 'GLU': ('OE1', 'OE2'),
         'SEP': ('O1P', 'O2P', 'O3P'), 'TPO': ('O1P', 'O2P', 'O3P')}
DONOR = {'ARG': ('NE', 'NH1', 'NH2'), 'LYS': ('NZ',), 'ASN': ('ND2',),
         'GLN': ('NE2',), 'HIS': ('ND1', 'NE2'), 'TRP': ('NE1',),
         'SER': ('OG',), 'THR': ('OG1',), 'TYR': ('OH',)}


def dihe(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(np.dot(np.cross(b1, v), w), np.dot(v, w)))


def rot(ap, ad, pts, deg):
    k = ad / np.linalg.norm(ad)
    th = math.radians(deg); c, s = math.cos(th), math.sin(th)
    return {n: ap + (p - ap) * c + np.cross(k, p - ap) * s
            + k * np.dot(k, p - ap) * (1 - c) for n, p in pts.items()}


def residue(st_, ch, pos):
    nums = sorted(aa_residues(st_[ch]))
    assert len(nums) == PEP_LEN, len(nums)
    return nums[pos - 1], st_[ch][nums[pos - 1]]


def flat(st_, skip, centre=None):
    """Heavy atoms except the skipped (chain,resnum) set, with q and donor.
    Restricted to ENV_R of `centre`: a pose-independent constant otherwise."""
    P, Q, D = [], [], []
    for ch, rs in st_.items():
        for rn, at in rs.items():
            if (ch, rn) in skip:
                continue
            if centre is not None and 'CA' in at and \
                    float(np.linalg.norm(at['CA'] - centre)) > ENV_R + 8.0:
                continue
            nm = at.get('name', '')
            for an, xyz in at.items():
                if an == 'name' or not isinstance(xyz, np.ndarray):
                    continue
                q = 0.0
                if an in POSCH.get(nm, ()):
                    q = 1.0 / len(POSCH[nm])
                elif an in NEGCH.get(nm, ()):
                    q = (-2.0 if nm in ('SEP', 'TPO') else -1.0) / len(NEGCH[nm])
                P.append(xyz); Q.append(q)
                D.append(an in DONOR.get(nm, ()) or an == 'N')
    return np.array(P), np.array(Q), np.array(D, bool)


def inter(aP, aQ, aD, bP, bQ, bD):
    """Interaction energy between two atom groups: H-bond + Coulomb + steric."""
    if len(aP) == 0 or len(bP) == 0:
        return 0.0
    d = np.linalg.norm(aP[:, None, :] - bP[None, :, :], axis=2)
    d = np.clip(d, 0.6, None)
    e = -4.0 * float((np.clip((3.5 - d) / 0.9, 0, 1)
                      * (aD[:, None] & ~bD[None, :]
                         | ~aD[:, None] & bD[None, :])).sum())
    e += float(np.sum(332.0 * aQ[:, None] * bQ[None, :] / (4.0 * d * d)))
    e += 25.0 * float(np.sum(np.clip(3.0 - d, 0, None) ** 2))
    return e


def grp(at, names, nm):
    P, Q, D = [], [], []
    for an in names:
        xyz = at[an]
        q = 0.0
        if an in POSCH.get(nm, ()):
            q = 1.0 / len(POSCH[nm])
        elif an in NEGCH.get(nm, ()):
            q = (-2.0 if nm in ('SEP', 'TPO') else -1.0) / len(NEGCH[nm])
        P.append(xyz); Q.append(q)
        D.append(an in DONOR.get(nm, ()) or an == 'N')
    return np.array(P), np.array(Q), np.array(D, bool)


def main():
    xs = read_atoms_cif(XTAL)
    xm, xp = chains_of(xs)
    xnum, xr = residue(xs, xp, POS)
    assert xr['name'] == 'SEP'
    tP = xr['P']
    print(__doc__)
    print('  SEP grid %.0f deg, ARG/LYS grid %.0f deg, %d alternations.'
          % (STEP, ARGSTEP, ITER))
    print()
    print('  %-18s %4s %9s %11s %11s %9s' % ('arm', 'n', 'P now', 'P REPACKED',
                                             'reachable', 'removed'))
    sg = np.arange(-180.0, 180.0, STEP)
    ag = np.arange(-180.0, 180.0, ARGSTEP)
    for arm in ('g63_free_s202', 'g63_free_s303'):
        fs = sorted(glob.glob(R + '/' + arm + '/**/*.cif', recursive=True))
        if not fs:
            print('  %-18s MISSING' % arm); continue
        now, out, rch, moved = [], [], [], []
        for f in fs:
            ps = read_atoms_cif(f)
            pm, pp = chains_of(ps)
            fa, fb = frame_ca(ps, pm), frame_ca(xs, xm)
            sh = sorted(set(fa) & set(fb)); assert len(sh) >= 120
            T = kabsch(np.array([fa[n] for n in sh]), np.array([fb[n] for n in sh]))
            S = {c: {rn: {k: (T(v) if isinstance(v, np.ndarray) else v)
                          for k, v in at.items()} for rn, at in rs.items()}
                 for c, rs in ps.items()}
            pnum, sep = residue(S, pp, POS)
            assert sep['name'] == 'SEP' and pnum == xnum
            now.append(float(np.linalg.norm(sep['P'] - tP)))
            past = [n for n in sep if n not in BB]
            beyond = [n for n in past if n != 'OG']
            oxn = [n for n in beyond if n in PHOS_O]
            assert 'P' in beyond and len(oxn) == 3
            # which receptor side chains to repack
            # Select on the SIDE CHAIN's own reach, not on CA. An arginine
            # extends 6-7 A past its CA, so a CA-distance filter excludes the
            # very residues whose guanidinium contacts the phosphate -- it
            # selected 1 and 0 residues and the repack never ran.
            # EVERY chain, not just the MHC. This peptide is RRFsRsPIRR: three
            # of its own arginines (R1, R2, R5) sit 5.5-6.7 A from the SEP CB
            # and are the phosphate's most likely salt-bridge partners.
            # Scanning the MHC chain alone found only Arg62 and left them out.
            rp = []
            for ch2, rs2 in S.items():
                for rn, at in rs2.items():
                    if (ch2, rn) == (pp, pnum):
                        continue
                    nm = at.get('name')
                    if nm not in ('ARG', 'LYS'):
                        continue
                    chis = ARG_CHI if nm == 'ARG' else LYS_CHI
                    need = set(chis[0][2]) | {'CB', 'CG'}
                    if not need <= set(at):
                        continue
                    dmin = min(float(np.linalg.norm(at[a] - sep['CB']))
                               for a in need if isinstance(at[a], np.ndarray))
                    if dmin < RAD:
                        rp.append((ch2, rn))
            nmoved = 0
            for _ in range(ITER):
                # ---- step 1: phosphate, receptor fixed
                envP, envQ, envD = flat(S, {(pp, pnum)}, sep['CB'])
                best, bsep = 1e18, None
                for d1 in sg:
                    a = dict(sep); a.update(rot(sep['CB'], sep['CB'] - sep['CA'],
                                                {n: sep[n] for n in past}, d1))
                    for d2 in sg:
                        b = dict(a); b.update(rot(a['OG'], a['OG'] - a['CB'],
                                                  {n: a[n] for n in beyond}, d2))
                        gp = grp(b, [n for n in past], 'SEP')
                        E = inter(*gp, envP, envQ, envD)
                        E += 0.5 * (1 + math.cos(3 * math.radians(
                            dihe(b['N'], b['CA'], b['CB'], b['OG']))))
                        if E < best:
                            best, bsep = E, b
                sep = bsep; S[pp][pnum] = dict(sep, name='SEP')
                # ---- step 2: each ARG/LYS, phosphate fixed
                for ch, rn in rp:
                    at = S[ch][rn]; nm = at['name']
                    chis = ARG_CHI if nm == 'ARG' else LYS_CHI
                    names = sorted({x for _, _, mv in chis for x in mv}
                                   | {'CB', 'CG'})
                    envP2, envQ2, envD2 = flat(S, {(ch, rn)}, at['CA'])
                    bE, bat = 1e18, None
                    for t in ag:
                        for u in ag:
                            c = dict(at)
                            c.update(rot(c[chis[0][0]], c[chis[0][1]] - c[chis[0][0]],
                                         {n: c[n] for n in chis[0][2]}, t))
                            c.update(rot(c[chis[1][0]], c[chis[1][1]] - c[chis[1][0]],
                                         {n: c[n] for n in chis[1][2]}, u))
                            E = inter(*grp(c, names, nm), envP2, envQ2, envD2)
                            if E < bE:
                                bE, bat = E, c
                    if bat is not None:
                        d = max(float(np.linalg.norm(bat[n] - at[n]))
                                for n in names)
                        if d > 0.1:
                            nmoved += 1
                        S[ch][rn] = dict(bat, name=nm)
            out.append(float(np.linalg.norm(sep['P'] - tP)))
            moved.append(nmoved)
            # reachability ceiling for reference
            bst = 1e18
            for d1 in sg:
                a = dict(sep); a.update(rot(sep['CB'], sep['CB'] - sep['CA'],
                                            {n: sep[n] for n in past}, d1))
                for d2 in sg:
                    b = dict(a); b.update(rot(a['OG'], a['OG'] - a['CB'],
                                              {n: a[n] for n in beyond}, d2))
                    bst = min(bst, float(np.linalg.norm(b['P'] - tP)))
            rch.append(bst)
        print('  %-18s %4d %9.3f %11.3f %11.3f %8.1f%%' % (
            arm, len(fs), st.mean(now), st.mean(out), st.mean(rch),
            100.0 * (st.mean(now) - st.mean(out)) / st.mean(now)))
        print('  %-18s      %d ARG/LYS in range; repack moves made (median) %d'
              % ('', len(rp), int(st.median(moved))))
    print()
    print('  NO crystal coordinate enters the selection path; tP reports error only.')


if __name__ == '__main__':
    main()
