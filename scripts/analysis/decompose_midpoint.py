"""Split the two per-state errors into a SHARED component and a DIFFERENTIAL component.

With e_A = pred_A - truth_A and e_B = pred_B - truth_B, both expressed in ONE common frame:

    m = (e_A + e_B) / 2      the shared error: where the pair sits as a whole
    d = (e_B - e_A) / 2      the differential error: half the displacement error

    |e_A|^2 + |e_B|^2  ==  2|m|^2 + 2|d|^2        (exact, asserted below)

So per-state accuracy and differential accuracy are not independent quantities -- they are two
orthogonal halves of the same error budget. An intervention can reduce |d| while increasing
|m|, which LOOKS like "both states got worse" in per-state RMSD while in fact the pair has
drifted together and the relation between the states has improved. That distinction is the
whole point of this script, and per-state RMSD alone cannot make it.

The common frame matters: both states are Kabsch-aligned onto the SAME reference (chain-A
groove CAs of truth_A), exactly as displacement_vector_error.py does. Aligning each state to
its own truth would absorb the shared component into the alignment and report m ~ 0 by
construction.

m is split further:
    m_trans  -- the mean of m over peptide atoms: a rigid translation of the whole peptide
    m_resid  -- what is left: a shared change of SHAPE
Both states sliding together in the groove shows up in m_trans; both states deforming the same
way shows up in m_resid.
"""
import sys, numpy as np
sys.path.insert(0, "scripts")
import score_state_contrast as S

def components(arm, a, b):
    ra, rb = S.Rec(a, arm), S.Rec(b, arm)
    for r in (ra, rb):
        ok, msg = r.order_ok()
        if not ok:
            raise RuntimeError(msg)
    ga, gb = ra.groove_map(), rb.groove_map()
    sg = sorted(set(ga) & set(gb))
    GA = np.array([ga[k] for k in sg]); GB = np.array([gb[k] for k in sg])
    ref = ra.true[GA]
    TB = S.kabsch(rb.true[GB], ref)
    pa, pb = S.peptide_map(ra), S.peptide_map(rb)
    sp = sorted(set(pa) & set(pb))
    PA = np.array([pa[k] for k in sp]); PB = np.array([pb[k] for k in sp])
    npos = len(sp)
    xa = ra.true[PA]
    xb = TB(rb.true[PB])
    n = min(len(ra.pred), len(rb.pred))
    if n == 0:
        raise RuntimeError("no samples read")
    A = np.stack([S.kabsch(ra.pred[k][GA], ref)(ra.pred[k][PA]) for k in range(n)])
    B = np.stack([S.kabsch(rb.pred[k][GB], ref)(rb.pred[k][PB]) for k in range(n)])
    eA = A - xa
    eB = B - xb
    m = (eA + eB) / 2.0
    d = (eB - eA) / 2.0
    rms = lambda v: np.sqrt((v ** 2).sum((1, 2)) / npos)
    # the identity, per sample, to float tolerance
    lhs = (eA ** 2).sum((1, 2)) + (eB ** 2).sum((1, 2))
    rhs = 2 * (m ** 2).sum((1, 2)) + 2 * (d ** 2).sum((1, 2))
    gap = float(np.abs(lhs - rhs).max())
    assert gap < 1e-6 * max(1.0, float(lhs.max())), f"decomposition identity broken by {gap:g}"
    mt = m.mean(1, keepdims=True)                      # rigid translation of the peptide
    return dict(n=n, npos=npos, eA=rms(eA), eB=rms(eB), m=rms(m), d=rms(d),
                m_trans=np.sqrt((mt ** 2).sum((1, 2)) / 1.0).ravel(),
                m_resid=rms(m - mt), gap=gap)

def se(v):
    return float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else float("nan")

if __name__ == "__main__":
    av = sys.argv
    arms = av[av.index("--arms") + 1].split(",") if "--arms" in av else []
    pair = av[av.index("--pair") + 1].split(":") if "--pair" in av else ["4nny", "4nnx"]
    root = av[av.index("--root") + 1] if "--root" in av else "runs/eval_val99"
    if not arms:
        sys.exit("usage: --arms a,b,c [--pair 4nny:4nnx] [--root runs/eval_val99]")
    a, b = pair
    print(f"pair {a}/{b}   |e_A|^2+|e_B|^2 = 2|m|^2+2|d|^2, one common frame\n")
    print("%-26s%4s%8s%8s%10s%10s%10s%10s" %
          ("arm", "n", "rmsA", "rmsB", "shared m", "diff d", "m_trans", "m_resid"))
    out = {}
    for arm in arms:
        try:
            c = components(f"{root}/{arm}", a, b)
        except Exception as e:
            print("%-26s SKIP  %s: %s" % (arm, type(e).__name__, str(e)[:70]))
            continue
        out[arm] = c
        print("%-26s%4d%8.3f%8.3f%10.3f%10.3f%10.3f%10.3f" %
              (arm, c["n"], c["eA"].mean(), c["eB"].mean(), c["m"].mean(), c["d"].mean(),
               c["m_trans"].mean(), c["m_resid"].mean()))
        print("%-26s    %8s%8s%10s%10s%10s%10s" %
              ("  +/- 1 SE", f"{se(c['eA']):.3f}", f"{se(c['eB']):.3f}", f"{se(c['m']):.3f}",
               f"{se(c['d']):.3f}", f"{se(c['m_trans']):.3f}", f"{se(c['m_resid']):.3f}"))
    if len(out) >= 2:
        names = list(out)
        base = names[0]
        print(f"\nchange against `{base}` (negative = better):")
        print("%-26s%10s%10s%10s%10s" % ("arm", "d shared", "d diff", "d m_trans", "d m_resid"))
        for arm in names[1:]:
            c, z = out[arm], out[base]
            print("%-26s%+10.3f%+10.3f%+10.3f%+10.3f" %
                  (arm, c["m"].mean() - z["m"].mean(), c["d"].mean() - z["d"].mean(),
                   c["m_trans"].mean() - z["m_trans"].mean(),
                   c["m_resid"].mean() - z["m_resid"].mean()))
        print("\nREADING IT: differential down with shared UP means the pair drifted together")
        print("and the relation between the states improved -- per-state RMSD alone reads that")
        print("as both states degrading. Shared error concentrated in m_trans is the peptide")
        print("sliding in the groove as a unit; in m_resid it is a shared change of shape.")
