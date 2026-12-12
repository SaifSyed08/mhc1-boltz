#!/usr/bin/env python3
"""Score a Protenix restraint experiment in Angstroms against the 7DYN crystal.

Answers three questions, in this order, and REFUSES to report the third unless
the second passes:

  1. free arm  -- where does the unrestrained model put the P4 phosphate?
  2. FORCING CONTROL -- a restraint demanding 2-3 A where the crystal has ~21 A.
     If the forcing arm is indistinguishable from free, the constraint channel is
     dead and nothing else in the run means anything. This exists because the
     previous restraint result was VOIDED THREE TIMES, the last time because the
     contact embedder was never enabled and the real-vs-sham md5 argument was
     circular (different inputs give different outputs by construction).
  3. real arm -- does a single satisfiable distance (phosphate->Glu63 OE2,
     4.47 A in the crystal) close the +3.70 A gap documented in
     reports/RESULT_p4_glu63_refusal.md?

Distances only. Burial is a projection that already reversed one conclusion here.
"""
import sys, pathlib, statistics as st, argparse
import numpy as np, gemmi

PHOS = ('O1P', 'O2P', 'O3P', 'P')
TARGETS = {'glu63': (63, 'GLU', ('OE1', 'OE2')),
           'arg62': (62, 'ARG', ('NE', 'NH1', 'NH2')),
           'glu53': (53, 'GLU', ('OE1', 'OE2'))}   # the forcing-control partner


def chains(path):
    st_ = gemmi.read_structure(str(path))
    st_.setup_entities()
    return st_[0]


def split(model):
    """Peptide = shortest polymer chain. Never 'smallest by atom count': that
    picks solvent, which is how an earlier pass scored the wrong residue and
    reported a published assignment as fabricated."""
    polys = []
    for ch in model:
        res = [r for r in ch if r.name not in ('HOH', 'GOL', 'CL', 'NA', 'ACT', 'SO4', 'EDO')]
        if len(res) >= 5:
            polys.append(res)
    polys.sort(key=len)
    return polys[0], max(polys, key=len)


def phos_atoms(res):
    return [np.array([a.pos.x, a.pos.y, a.pos.z]) for a in res if a.name in PHOS]


def dist(path, pos, which):
    seqid, rname, atoms = TARGETS[which]
    pep, mhc = split(chains(path))
    if pos > len(pep):
        return None
    po = phos_atoms(pep[pos - 1])
    if not po:
        return None
    for r in mhc:
        if r.seqid.num == seqid and r.name == rname:
            vals = [min(float(np.linalg.norm(np.array([a.pos.x, a.pos.y, a.pos.z]) - o))
                        for o in po) for a in r if a.name in atoms]
            if vals:
                return min(vals)
    return None


def arm(root, pos, which):
    out = []
    for f in sorted(pathlib.Path(root).rglob('*_sample_*.cif')):
        v = dist(f, pos, which)
        if v is not None:
            out.append(v)
    return out


def summarise(label, v):
    if not v:
        return f'  {label:14s} NO DATA'
    sd = st.stdev(v) if len(v) > 1 else 0.0
    return (f'  {label:14s} n={len(v):3d}  mean {st.mean(v):6.2f}  sd {sd:5.2f}  '
            f'min {min(v):6.2f}  max {max(v):6.2f}')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', default='protenix_base_constraint_v0.5.0')
    ap.add_argument('--crystal', default='data/7dyn.cif')
    ap.add_argument('--pos', type=int, default=4)
    a = ap.parse_args()
    base = pathlib.Path('runs/protenix') / a.model

    print(f'crystal reference: {a.crystal}, peptide position {a.pos}')
    for w in ('arg62', 'glu63', 'glu53'):
        print(f'  crystal phosphate->{w}: {dist(a.crystal, a.pos, w):.2f} A')

    arms = {n: base / f'g63_{n}' for n in ('free', 'real', 'force')}
    missing = [n for n, p in arms.items() if not p.is_dir()]
    if missing:
        print(f'\nmissing arms: {missing} -- run not finished')
        return 1

    print('\n=== STEP 2 (GATE): does the FORCING control deform the structure? ===')
    print('   restraint demands phosphate->Glu53 at 2-3 A; crystal has 20.94 A')
    print('   BASELINE IS THE *REAL* ARM, NOT FREE. Merely having a constraint key')
    print('   present shifted Protenix output by up to 2.7 A without honouring its')
    print('   content: on protenix_base_default_v1.0.0, real and sham restraints whose')
    print('   windows differ by 4 A agreed to <0.3 A on the very pairs they named')
    print('   (RESULT_protenix_constraint_dead.md). Comparing force against free would')
    print('   credit that presence artefact as conditioning -- which is how the earlier')
    print('   result was voided. Both arms here carry a constraint and differ only in')
    print('   content, so a difference between them can only be content.')
    f_base = arm(arms['real'], a.pos, 'glu53')
    f_forc = arm(arms['force'], a.pos, 'glu53')
    print(summarise('real-content', f_base))
    print(summarise('forced', f_forc))
    if not f_base or not f_forc:
        print('\n   INCONCLUSIVE: no data')
        return 1
    shift = st.mean(f_base) - st.mean(f_forc)   # content control, not free
    pooled = (st.pstdev(f_base) + st.pstdev(f_forc)) / 2 or 1e-9
    print(f'\n   forcing moved the phosphate {shift:+.2f} A toward Glu53 '
          f'({shift/pooled:.1f}x the within-arm sd)')
    if shift < 2.0:
        print('   >>> GATE FAILED. The channel did not visibly deform the output under a')
        print('   >>> restraint it could only satisfy by moving ~18 A. Treat the real arm')
        print('   >>> as MEANINGLESS -- this is the 4th void, not a null result.')
        return 2
    print('   >>> GATE PASSED: the constraint channel is live on this checkpoint.')

    print('\n=== STEP 3: does the real restraint close the Glu63 gap? ===')
    c = dist(a.crystal, a.pos, 'glu63')
    g_free = arm(arms['free'], a.pos, 'glu63')
    g_real = arm(arms['real'], a.pos, 'glu63')
    print(summarise('free', g_free))
    print(summarise('restrained', g_real))
    print(f'  {"crystal":14s}      {c:6.2f}')
    if g_free and g_real:
        print(f'\n   free error {st.mean(g_free)-c:+.2f} A -> restrained '
              f'{st.mean(g_real)-c:+.2f} A')
        print(f'   samples satisfying the 3.97-4.97 A window: '
              f'{sum(1 for v in g_real if 3.97<=v<=4.97)}/{len(g_real)}')
    print('\n   NOTE: closing this gap is necessary, not sufficient. Check the peptide')
    print('   Ca RMSD too -- a restraint can satisfy one distance by wrecking the pose.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
