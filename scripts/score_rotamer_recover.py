#!/usr/bin/env python3
"""RECOVER THE PHOSPHATE POSITION FROM THE MODEL'S OWN OUTPUT, PROSPECTIVELY.

The reachability scan (sidechain_ceiling.py) showed the model's own backbone can
place the phosphorus to 0.125-0.186 A if (chi1, chi2) are chosen correctly, so
the whole phosphate error is a rotamer SELECTION problem. This picks the rotamer
with a physical score and NEVER with the answer.

WHAT IS AND IS NOT USED. Selection uses only the model's own predicted complex:
the model's receptor atoms, the model's peptide backbone, the model's CB. The
crystal is used for EVALUATION ONLY, after the choice is made. No deposit
distance, no family statistic and no restraint enters the score.

THE SCORE, in kcal/mol-ish arbitrary units (sign: lower is better):
  * salt bridge / H-bond: each phosphate oxygen gets a well for every receptor
    donor N/O in range, depth tapering from 2.6 to 3.5 A.
  * Coulomb: the SEP dianion (-2 spread over three phosphate oxygens) against
    formal charges on Arg/Lys/His(+) and Asp/Glu(-), distance-dependent
    dielectric eps = 4r, the standard cheap screening model.
  * steric: hard penalty inside 3.0 A for any heavy-atom pair, which is what
    keeps the phosphate out of the protein.
  * torsional: a mild preference for staggered chi1, so that in the absence of
    any interaction the result is a normal rotamer rather than an eclipsed one.
"""
import sys, glob, math, statistics as st
import numpy as np
sys.path.insert(0, '/Users/saifsyed08/work/mhc1-boltz/scripts')
from score_restraint_v2 import (read_atoms_cif, aa_residues, frame_ca, kabsch,
                                chains_of, PEP_LEN)

XTAL = '/Users/saifsyed08/work/structures/7dyn.cif'
R = '/Users/saifsyed08/work/ls6-pull/protenix_v2'
POS = 4
BACKBONE = {'name', 'N', 'CA', 'C', 'O', 'CB', 'OXT'}
PHOS_O = ('O1P', 'O2P', 'O3P', 'OP1', 'OP2', 'OP3')
STEP = 5.0
CUT = 8.0
POSCH = {'ARG': ('NH1', 'NH2', 'NE'), 'LYS': ('NZ',), 'HIS': ('ND1', 'NE2')}
NEGCH = {'ASP': ('OD1', 'OD2'), 'GLU': ('OE1', 'OE2'),
         # the OTHER phospho residue carries -2 and was missing entirely; two
         # phosphates repel, which is a first-order term for this peptide
         # (RRFsRsPIRR has a second SEP at position 6)
         'SEP': ('O1P', 'O2P', 'O3P'), 'TPO': ('O1P', 'O2P', 'O3P'),
         'PTR': ('O1P', 'O2P', 'O3P')}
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


def residue(st_, chain, pos):
    nums = sorted(aa_residues(st_[chain]))
    assert len(nums) == PEP_LEN, len(nums)
    return nums[pos - 1], st_[chain][nums[pos - 1]]


def superpose(ps, pm, xs, xm):
    fa, fb = frame_ca(ps, pm), frame_ca(xs, xm)
    sh = sorted(set(fa) & set(fb))
    assert len(sh) >= 120, len(sh)
    return kabsch(np.array([fa[n] for n in sh]), np.array([fb[n] for n in sh]))


SIDECHAIN_BB = {'name', 'N', 'CA', 'C', 'O', 'CB', 'OXT'}


def graft_sidechains(ps_t, xs_sup, mhc_p, mhc_x, centre, radius=10.0):
    """ORACLE PROBE, mechanism only, never a method. Replace the MODEL's
    receptor SIDE-CHAIN atoms with the CRYSTAL's, for residues near the site,
    leaving the backbone and the peptide untouched. Then ask whether the
    physical score can find the right phosphate rotamer.

    The point: the model misplaces Arg62's guanidinium by ~5 A
    (RESULT_the_anchors_are_wrong_too.md). If the phosphate is being placed to
    bind a MISPLACED arginine, then grafting the true side chains should make
    the score suddenly rank the true phosphate pose well. If the rank does not
    move, the receptor side chains are not the cause."""
    out = {c: {rn: dict(at) for rn, at in rs.items()} for c, rs in ps_t.items()}
    n = 0
    for rn, xat in xs_sup[mhc_x].items():
        if rn not in out[mhc_p]:
            continue
        mat = out[mhc_p][rn]
        if mat.get('name') != xat.get('name'):
            continue
        if 'CA' not in xat or float(np.linalg.norm(xat['CA'] - centre)) > radius:
            continue
        for an, xyz in xat.items():
            if an in SIDECHAIN_BB or not isinstance(xyz, np.ndarray):
                continue
            if an in mat:
                mat[an] = xyz
                n += 1
    return out, n


def environment(st_, skip_chain, skip_res, centre):
    """Receptor heavy atoms near the site, with charge and donor flags.
    Built from the MODEL's own structure -- never the crystal."""
    P, Q, D = [], [], []
    for ch, residues in st_.items():
        for rn, at in residues.items():
            if ch == skip_chain and rn == skip_res:
                continue
            nm = at.get('name', '')
            for an, xyz in at.items():
                if an == 'name' or not isinstance(xyz, np.ndarray):
                    continue
                if float(np.linalg.norm(xyz - centre)) > CUT + 6.0:
                    continue
                q = 0.0
                if an in POSCH.get(nm, ()):
                    q = +1.0 / len(POSCH[nm])
                elif an in NEGCH.get(nm, ()):
                    q = (-2.0 if nm in ('SEP', 'TPO', 'PTR') else -1.0) \
                        / len(NEGCH[nm])
                don = an in DONOR.get(nm, ()) or an == 'N'
                P.append(xyz); Q.append(q); D.append(don)
    return np.array(P), np.array(Q), np.array(D, bool)


def energy(ox, pz, env):
    """ox: phosphate oxygen coords (k,3). pz: the P atom. env: (P,Q,D)."""
    EP, EQ, ED = env
    if len(EP) == 0:
        return 0.0
    d = np.linalg.norm(ox[:, None, :] - EP[None, :, :], axis=2)   # (k, m)
    e = 0.0
    # H-bond / salt-bridge well on donors
    w = np.clip((3.5 - d) / 0.9, 0.0, 1.0) * ED[None, :]
    e -= 4.0 * float(w.sum())
    # Coulomb, charge -2/k per oxygen, eps = 4r
    qox = -2.0 / len(ox)
    with np.errstate(divide='ignore'):
        e += float(np.sum(332.0 * qox * EQ[None, :] / (4.0 * d * d)))
    # steric: phosphate oxygens AND the P atom
    dd = np.vstack([d, np.linalg.norm(pz - EP, axis=1)[None, :]])
    e += 25.0 * float(np.sum(np.clip(3.0 - dd, 0.0, None) ** 2))
    return e


def main():
    xs = read_atoms_cif(XTAL)
    xm, xp = chains_of(xs)
    xnum, xr = residue(xs, xp, POS)
    assert xr['name'] == 'SEP'
    tP = xr['P']
    print(__doc__)
    print('  grid %.0f deg; selection sees only the model, never the crystal.'
          % STEP)
    print()
    print('  %-18s %4s %9s %11s %11s %9s' % (
        'arm', 'n', 'P now', 'P RECOVERED', 'reachable', 'removed'))
    grid = np.arange(-180.0, 180.0, STEP)
    for arm in ('g63_free_s202', 'g63_free_s303'):
        fs = sorted(glob.glob(R + '/' + arm + '/**/*.cif', recursive=True))
        if not fs:
            print('  %-18s MISSING' % arm); continue
        now, rec, rch, ranks = [], [], [], []
        recg, ranksg, tot, grafted = [], [], 0, 0
        for f in fs:
            ps = read_atoms_cif(f)
            pm, pp = chains_of(ps)
            T = superpose(ps, pm, xs, xm)
            pnum, praw = residue(ps, pp, POS)
            assert praw['name'] == 'SEP' and pnum == xnum
            pr = {n: T(v) for n, v in praw.items() if n != 'name'}
            ps_t = {c: {rn: {k: (T(v) if isinstance(v, np.ndarray) else v)
                             for k, v in at.items()}
                        for rn, at in rs.items()} for c, rs in ps.items()}
            env = environment(ps_t, pp, pnum, pr['CB'])
            xs_sup = {c: {rn: {k: v for k, v in at.items()}
                          for rn, at in rs.items()} for c, rs in xs.items()}
            ps_g, ngraft = graft_sidechains(ps_t, xs_sup, pm, xm, pr['CB'])
            env_g = environment(ps_g, pp, pnum, pr['CB'])
            past = [n for n in pr if n not in BACKBONE]
            beyond = [n for n in past if n != 'OG']
            oxn = [n for n in beyond if n in PHOS_O]
            assert 'P' in beyond and len(oxn) == 3, (beyond, oxn)
            now.append(float(np.linalg.norm(pr['P'] - tP)))
            poses, posesg = [], []
            bestE, bestP, bestR = 1e18, None, 1e18
            bestEg, bestPg = 1e18, None
            for d1 in grid:
                a = dict(pr); a.update(rot(pr['CB'], pr['CB'] - pr['CA'],
                                           {n: pr[n] for n in past}, d1))
                for d2 in grid:
                    b = dict(a); b.update(rot(a['OG'], a['OG'] - a['CB'],
                                              {n: a[n] for n in beyond}, d2))
                    E = energy(np.array([b[n] for n in oxn]), b['P'], env)
                    E += 0.5 * (1 + math.cos(3 * math.radians(
                        dihe(b['N'], b['CA'], b['CB'], b['OG']))))
                    err = float(np.linalg.norm(b['P'] - tP))
                    poses.append((E, err))
                    Eg = energy(np.array([b[n] for n in oxn]), b['P'], env_g)
                    Eg += 0.5 * (1 + math.cos(3 * math.radians(
                        dihe(b['N'], b['CA'], b['CB'], b['OG']))))
                    posesg.append((Eg, err))
                    if E < bestE:
                        bestE, bestP = E, err
                    if Eg < bestEg:
                        bestEg, bestPg = Eg, err
                    bestR = min(bestR, err)
            rec.append(bestP); rch.append(bestR)
            # where does a near-correct pose sit in the score's ranking?
            recg.append(bestPg); grafted = ngraft
            for lst, acc in ((poses, ranks), (posesg, ranksg)):
                lst.sort(key=lambda t: t[0])
                good = [i for i, (E, er) in enumerate(lst) if er < bestR + 0.25]
                acc.append(min(good) + 1 if good else len(lst))
            tot = len(poses)
        print('  %-18s %4d %9.3f %11.3f %11.3f %8.1f%%' % (
            arm, len(fs), st.mean(now), st.mean(rec), st.mean(rch),
            100.0 * (st.mean(now) - st.mean(rec)) / st.mean(now)))
        print('  %-18s      median rank of near-correct pose: %5d of %d'
              % ('(model receptor)', int(st.median(ranks)), tot))
        print('  %-18s %4s %9.3f %11.3f %11.3f %8.1f%%' % (
            '  + TRUE sidechains', len(fs), st.mean(now), st.mean(recg),
            st.mean(rch),
            100.0 * (st.mean(now) - st.mean(recg)) / st.mean(now)))
        print('  %-18s      median rank of near-correct pose: %5d of %d  '
              '(%d atoms grafted)' % ('(oracle probe)', int(st.median(ranksg)),
                                      tot, grafted))
    print()
    print('  P RECOVERED = chosen by the physical score alone.')
    print('  reachable   = the oracle best over the same grid (the ceiling).')


if __name__ == '__main__':
    main()
