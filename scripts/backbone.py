"""Backbone phi/psi, and the prior-reversion analysis of the P4 error.

Committed because RESULT_p4_backbone_dihedrals.md and the EPR phi work were
published WITHOUT their code -- the same unreproducibility that forced the
chi2 retraction. scripts/dihedrals.py covers chi1/chi2 only.

Three things live here:
  phi_psi(prev, res, next)  -- IUPAC: phi = C(i-1)-N(i)-CA(i)-C(i),
                                      psi = N(i)-CA(i)-C(i)-N(i+1)
  peptide(model)            -- shortest amino-acid polymer of >= 8 residues.
                               NEVER the shortest chain: that picks a ligand
                               (it returned a 2-residue "peptide" for 7RZJ).
  reversion(...)            -- is the model's (phi,psi) error pointed at the
                               canonical conformation for this position?

On medians: use statistics.median, not sorted(v)[len(v)//2]. The latter takes
the UPPER central value on an even-length list and published 7.7 where the true
median was 5.26, turning a 4.6x contrast into "about 3x".
"""
import math
import numpy as np


def torsion(a, b, c, d):
    p = [np.array([x.x, x.y, x.z]) for x in (a, b, c, d)]
    b0, b1, b2 = p[0] - p[1], p[2] - p[1], p[3] - p[2]
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - b0.dot(b1) * b1
    w = b2 - b2.dot(b1) * b1
    return math.degrees(math.atan2(np.cross(b1, v).dot(w), v.dot(w)))


def _at(res, name):
    a = res.find_atom(name, '*')
    return a.pos if a else None


def phi_psi(prev_res, res, next_res):
    """(phi, psi) in degrees; either may be None at a chain terminus."""
    phi = psi = None
    if prev_res is not None and _at(prev_res, 'C') is not None and all(
            _at(res, n) is not None for n in ('N', 'CA', 'C')):
        phi = torsion(_at(prev_res, 'C'), _at(res, 'N'), _at(res, 'CA'), _at(res, 'C'))
    if next_res is not None and _at(next_res, 'N') is not None and all(
            _at(res, n) is not None for n in ('N', 'CA', 'C')):
        psi = torsion(_at(res, 'N'), _at(res, 'CA'), _at(res, 'C'), _at(next_res, 'N'))
    return phi, psi


def peptide(model, lo=8, hi=12):
    """The shortest amino-acid polymer with lo <= n <= hi residues."""
    cands = []
    for ch in model:
        aa = [r for r in ch
              if r.find_atom('CA', '*') and r.find_atom('N', '*') and r.find_atom('C', '*')]
        if lo <= len(aa) <= hi:
            cands.append((len(aa), ch.name, aa))
    if not cands:
        return None
    cands.sort()
    return cands[0][2]


def angdiff(a, b):
    """Signed a-b wrapped to (-180, 180]."""
    return (a - b + 180) % 360 - 180


def circ(vals):
    """(circular mean, Mardia sd, R). Check R BEFORE quoting the mean: a low R
    means the mean sits where no sample is."""
    r = np.radians(vals)
    R = np.mean(np.exp(1j * r))
    Rl = float(abs(R))
    sd = math.degrees(math.sqrt(-2 * math.log(Rl))) if Rl > 0 else float('nan')
    return float(np.degrees(np.angle(R))), sd, Rl


def reversion(crystal, predicted, canonical):
    """Does the model's error point at the canonical conformation?

    Each argument is (phi, psi) in degrees. Returns a dict with the error
    vector, the crystal->canonical vector, the cosine between them, and how
    much of the gap the error closes.

    This is the test that inverted an earlier conclusion: an error 8.9 deg from
    parallel with crystal->canonical is prior reversion, NOT "an error nature
    does not make".
    """
    err = np.array([angdiff(predicted[0], crystal[0]), angdiff(predicted[1], crystal[1])])
    gap = np.array([angdiff(canonical[0], crystal[0]), angdiff(canonical[1], crystal[1])])
    ne, ng = np.linalg.norm(err), np.linalg.norm(gap)
    cos = float(err.dot(gap) / (ne * ng)) if ne and ng else float('nan')
    d_before = ng
    d_after = np.linalg.norm(gap - err)
    return {'error': err.tolist(), 'gap': gap.tolist(),
            'cos': cos, 'angle_deg': math.degrees(math.acos(max(-1.0, min(1.0, cos)))),
            'gap_before': float(d_before), 'gap_after': float(d_after),
            'fraction_closed': float((d_before - d_after) / d_before) if d_before else float('nan')}
