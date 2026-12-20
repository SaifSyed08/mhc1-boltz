"""Size the AF3-ReD residue-window force smoothing on a peptide, before porting it.

AF3-ReD (Ohnuki & Okazaki, JACS Au 2026, doi 10.1021/jacsau.6c00596) states that raw
repulsive forces fail because the denoiser has no bond-like constraints, and fixes it by
averaging the force over a sequence window of n_smooth = 10 Calpha either side:

    F~_i = -(1/N_i) * sum_{|j-i| <= n_smooth} grad_j V

Their targets are 300-900 residue proteins. Ours is a 9-12 residue peptide, so the window
spans the whole chain. This script measures what that does, on REAL displacement fields
taken from our own crystal pairs, before any code is written.

Two regimes, because the paper's collective variable is defined over the aligned set and
we would have to choose that set:

  A. CV = whole complex. The peptide is a few percent of the Calpha, so the repulsion is
     dominated by the MHC. Measured: the peptide's share of the squared force.
  B. CV = peptide only. Kabsch optimality makes sum_i (x_i - y_i) = 0 EXACTLY, so a
     uniform window covering the whole chain averages the force to zero. Measured: the
     fraction of force surviving smoothing, as a function of n_smooth.

The displacement field is not synthetic: d_i = x_i - y_i for two experimental structures of
the same system, which is the motion a repulsive bias would have to drive.
"""
import sys, os, itertools
import numpy as np
import gemmi

NOALT = ("", "\x00", " ")

def chains_ca(path):
    """Return {chain_name: (seqids, Nx3 CA coords)} for every polypeptide chain."""
    st = gemmi.read_structure(path)
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    out = {}
    for ch in st[0]:
        ids, xs = [], []
        for r in ch:
            a = r.find_atom("CA", "*")
            if a is None:
                continue
            if a.altloc not in NOALT and a.altloc != "A":
                continue
            ids.append(r.seqid.num); xs.append([a.pos.x, a.pos.y, a.pos.z])
        if len(xs) >= 5:
            out[ch.name] = (ids, np.asarray(xs, float))
    return out

def kabsch(P, Q):
    """Rotate+translate Q onto P. Returns Q aligned."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (Q - qc).T @ (P - pc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return (Q - qc) @ R.T + pc

def smooth(d, n):
    """AF3-ReD Eq. 6: uniform sequence window of +-n, N_i = number of CA in the window."""
    L = len(d)
    out = np.zeros_like(d)
    for i in range(L):
        lo, hi = max(0, i - n), min(L, i + n + 1)
        out[i] = d[lo:hi].mean(0)
    return out

def report(tag, Xp, Yp, Xall=None, Yall=None, npep=None):
    print(f"\n==== {tag}  peptide length {len(Xp)} ====")

    # ---- Regime B: CV = peptide only -------------------------------------------------
    Yb = kabsch(Xp, Yp)
    d = Xp - Yb
    mu = d.mean(0)
    print(f"  [B] CV = peptide only")
    print(f"      peptide Ca RMSD between the two states : {np.sqrt((d**2).sum(1).mean()):.3f} A")
    print(f"      |mean displacement| (must be ~0 by Kabsch): {np.linalg.norm(mu):.2e} A")
    tot = np.sqrt((d**2).sum())
    print(f"      n_smooth :  ||F~|| / ||F||   (fraction of repulsive force surviving)")
    for n in [0, 1, 2, 3, 4, 5, 6, 8, 10]:
        f = smooth(d, n)
        print(f"        {n:>2d}     :     {np.sqrt((f**2).sum())/tot:6.3f}"
              + ("   <- AF3-ReD default" if n == 10 else ""))

    # ---- Regime A: CV = whole complex ------------------------------------------------
    if Xall is not None:
        Ya = kabsch(Xall, Yall)
        D = Xall - Ya
        sq = (D**2).sum(1)
        pep_share = sq[:npep].sum() / sq.sum()
        print(f"  [A] CV = whole complex ({len(Xall)} Ca, peptide {npep})")
        print(f"      peptide share of total squared displacement : {pep_share:6.3%}")
        print(f"      peptide share of Ca count                   : {npep/len(Xall):6.3%}")
        dp = D[:npep]
        mup = dp.mean(0)
        internal = dp - mup
        print(f"      |mean peptide displacement| (survives full-window smoothing): "
              f"{np.linalg.norm(mup):.3f} A")
        frac_int = np.sqrt((internal**2).sum()) / np.sqrt((dp**2).sum())
        print(f"      internal (non-translational) fraction of peptide force      : "
              f"{frac_int:6.3f}")
        print(f"      -> a window spanning the peptide keeps the {1-frac_int**2:.1%} that is "
              f"rigid translation and discards the {frac_int**2:.1%} that is deformation")

def pick_peptide(d):
    """Shortest chain is the peptide."""
    return min(d.items(), key=lambda kv: len(kv[1][0]))

def main(pairs, cifdir):
    for a, b in pairs:
        pa = os.path.join(cifdir, a.upper() + ".cif")
        pb = os.path.join(cifdir, b.upper() + ".cif")
        if not (os.path.exists(pa) and os.path.exists(pb)):
            print(f"skip {a}/{b}: missing cif"); continue
        ca, cb = chains_ca(pa), chains_ca(pb)
        na, (ia, Xp) = pick_peptide(ca)
        nb, (ib, Yp) = pick_peptide(cb)
        if len(Xp) != len(Yp):
            print(f"skip {a}/{b}: peptide lengths differ {len(Xp)} vs {len(Yp)}"); continue

        # whole-complex set: peptide first, then every other chain by shared seqid
        Xall, Yall = [Xp], [Yp]
        for nm in sorted(set(ca) & set(cb)):
            if nm == na:
                continue
            ja, Ja = ca[nm]; jb, Jb = cb[nm]
            shared = sorted(set(ja) & set(jb))
            if len(shared) < 20:
                continue
            Xall.append(Ja[[ja.index(s) for s in shared]])
            Yall.append(Jb[[jb.index(s) for s in shared]])
        Xall = np.vstack(Xall); Yall = np.vstack(Yall)
        report(f"{a.upper()} -> {b.upper()}", Xp, Yp, Xall, Yall, len(Xp))

if __name__ == "__main__":
    cifdir = sys.argv[1]
    main([("7ciq", "7cir"), ("7ciq", "7dyn"), ("4nny", "4nnx"), ("3fqt", "3fqu")], cifdir)
