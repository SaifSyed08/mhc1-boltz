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
    # PEPTIDE-SELF-ALIGNED error: superimpose each predicted peptide onto its OWN truth using
    # the peptide atoms themselves. This removes rigid misplacement by construction and leaves
    # only internal conformational distortion. tests/test_differential_loss.py::M3 establishes
    # that fitting on the peptide destroys the displacement signal -- which is exactly why it
    # is the right tool HERE (isolating internal shape) and the wrong one for the loss.
    sA = np.stack([S.kabsch(A[k], xa)(A[k]) for k in range(n)]) - xa
    sB = np.stack([S.kabsch(B[k], xb)(B[k]) for k in range(n)]) - xb
    m = (eA + eB) / 2.0
    d = (eB - eA) / 2.0
    rms = lambda v: np.sqrt((v ** 2).sum((1, 2)) / npos)
    # the identity, per sample, to float tolerance
    lhs = (eA ** 2).sum((1, 2)) + (eB ** 2).sum((1, 2))
    rhs = 2 * (m ** 2).sum((1, 2)) + 2 * (d ** 2).sum((1, 2))
    gap = float(np.abs(lhs - rhs).max())
    assert gap < 1e-6 * max(1.0, float(lhs.max())), f"decomposition identity broken by {gap:g}"
    mt = m.mean(1, keepdims=True)                      # rigid translation of the peptide
    # RIGID vs INTERNAL. groove^2 = rigid^2 + internal^2 only when the self-fit is a pure
    # rigid motion of the already-groove-aligned coordinates, which it is (Kabsch). The
    # subtraction is clipped at 0 and the clip is REPORTED, because a negative value would
    # mean the premise failed rather than that rigid error is zero.
    gA, gB = rms(eA), rms(eB)
    iA, iB = rms(sA), rms(sB)
    rawA, rawB = gA ** 2 - iA ** 2, gB ** 2 - iB ** 2
    nclip = int((rawA < 0).sum() + (rawB < 0).sum())
    rigA = np.sqrt(np.clip(rawA, 0, None)); rigB = np.sqrt(np.clip(rawB, 0, None))
    # PER-RESIDUE: are the two states wrong in the SAME direction at each residue?
    # score_state_contrast.peptide_map returns {integer position -> CA atom index}: CA ONLY,
    # one atom per residue, keyed by position in the peptide (NOT by (chain, resnum, name)).
    # So `sp` is already the residue list and every group has exactly one atom. An earlier
    # version of this block indexed the key as k[1] expecting a tuple, which would have
    # raised rather than mis-grouped -- but every "RMSD" here is therefore a CA RMSD over
    # the peptide, not an all-atom one, and that is what the rows below mean.
    per = []
    for j, pos in enumerate(sp):
        va, vb = eA[:, j], eB[:, j]                    # (n, 3) error vector at this CA
        na = np.linalg.norm(va, axis=-1)
        nb = np.linalg.norm(vb, axis=-1)
        den = na * nb
        cs = np.where(den > 1e-9, (va * vb).sum(-1) / np.maximum(den, 1e-9), np.nan)
        per.append((pos, 1, float(na.mean()), float(nb.mean()), float(np.nanmean(cs))))
    return dict(n=n, npos=npos, eA=gA, eB=gB, m=rms(m), d=rms(d),
                m_trans=np.sqrt((mt ** 2).sum((1, 2)) / 1.0).ravel(),
                m_resid=rms(m - mt), gap=gap,
                intA=iA, intB=iB, rigA=rigA, rigB=rigB, nclip=nclip, per=per)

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
    print(f"pair {a}/{b}   |e_A|^2+|e_B|^2 = 2|m|^2+2|d|^2, one common frame")
    print("NOTE: the peptide set is CA atoms only (one per residue), so every RMS below is a")
    print("      CA RMS over the peptide, and per-residue == per-atom.\n")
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
        print("%-26s    groove_A=%.3f internal_A=%.3f rigid_A=%.3f | groove_B=%.3f "
              "internal_B=%.3f rigid_B=%.3f%s" %
              ("", c["eA"].mean(), c["intA"].mean(), c["rigA"].mean(), c["eB"].mean(),
               c["intB"].mean(), c["rigB"].mean(),
               ("  !! %d clipped" % c["nclip"]) if c["nclip"] else ""))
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
        print("\nPER-RESIDUE (groove frame): |e| per state and the cosine between the two")
        print("states' mean error vectors. cos ~ +1 means both states are displaced the SAME")
        print("way at that residue -- shared misplacement. cos ~ -1 means they are pushed")
        print("apart, which is differential error.")
        for arm in names:
            print(f"  {arm}")
            print("    %5s%5s%9s%9s%9s" % ("res", "nat", "|e_A|", "|e_B|", "cos"))
            for r, nat, na, nb, cs in out[arm]["per"]:
                print("    %5s%5d%9.3f%9.3f%+9.3f" % (r, nat, na, nb, cs))
        print("\nREADING IT: differential down with shared UP means the pair drifted together")
        print("and the relation between the states improved -- per-state RMSD alone reads that")
        print("as both states degrading. Shared error concentrated in m_trans is the peptide")
        print("sliding in the groove as a unit; in m_resid it is a shared change of shape.")
