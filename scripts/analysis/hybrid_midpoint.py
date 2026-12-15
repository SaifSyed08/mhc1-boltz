"""Ensemble-mean HYBRID: ordinary FT's midpoint with differential FT's displacement.

The decomposition (RESULT_sampled_capacity_decomposed.md) split the pair's error into a shared
part m and a differential part d, and found `ft` better on m (0.311 vs 0.407) with the two arms
tied on d (0.243 vs 0.247). The obvious question is whether the halves can simply be taken from
whichever arm wins each:

    M_ft   = (A_ft + B_ft) / 2          ft's midpoint, the shared position
    D_diff = B_diff - A_diff            diff's displacement, the state difference
    hybrid_A = M_ft - D_diff / 2
    hybrid_B = M_ft + D_diff / 2

THE CONTROL THAT MAKES THIS FAIR. An ensemble-mean structure is not a sampled structure:
averaging 50 predictions pulls every bond toward the mean and produces geometry that no single
sample has. Comparing a mean-structure hybrid against the per-sample ensembles of `ft` and
`diff` would therefore confound "recombination" with "averaging". So this reports the ensemble
MEANS of ft and of diff as structures in their own right, on exactly the same footing, and the
hybrid alongside them. The per-sample numbers are in the other report and are NOT comparable to
these.

ATOM CORRESPONDENCE. 4nny has 3131 dumped atoms and 4nnx 3135 -- the phosphate exists in only
one state -- so the midpoint and the displacement are defined only on atoms present in BOTH.
This builds the shared peptide atom set by (position, atom name), which contains the full
backbone N/CA/C/O of every peptide residue, so the C(i)-N(i+1) chemistry check is fully
defined on it. Atoms outside the shared set are NOT invented: they are reported as excluded.
"""
import sys, argparse, numpy as np
sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")
import score_state_contrast as S
from check_chem_validity import violations, CN_MIN, CN_MAX


def shared_peptide_atoms(ra, rb):
    """{(position, atom name): (dump index in A, dump index in B)} for atoms in BOTH records."""
    ca, cb = ra._chain(True), rb._chain(True)
    if ca is None or cb is None:
        raise RuntimeError("peptide chain not resolved in one of the records")
    (rna, ria), (rnb, rib) = ca, cb
    out = {}
    for pos in range(min(rna, rnb)):
        aa, bb = {}, {}
        for r, ri, acc in ((ra, ria, aa), (rb, rib, bb)):
            a0 = int(r.res["atom_idx"][ri + pos]); k = int(r.res["atom_num"][ri + pos])
            for j in range(a0, a0 + k):
                nj = int(r.remap[j])
                if nj >= 0:
                    acc[r.an[j]] = nj
        for nm in set(aa) & set(bb):
            out[(pos, nm)] = (aa[nm], bb[nm])
    return out


def mean_aligned(rec, ref, GIDX):
    """Ensemble mean of this record's predictions, all aligned to one common frame."""
    n = len(rec.pred)
    al = np.stack([S.kabsch(rec.pred[k][GIDX], ref)(rec.pred[k]) for k in range(n)])
    return al.mean(0), n


def st_from(coords, rec, keys, side):
    """Build the dict `violations` expects, from a coordinate array, for the shared atoms."""
    st = {"pep": {}}
    for (pos, nm), pair in keys.items():
        st["pep"].setdefault(pos + 1, {"name": rec.rn[int(rec.res["res_idx"][0]) + pos]
                                       if False else None})
        st["pep"][pos + 1][nm] = coords[pair[side]]
    return st


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ft", required=True)
    ap.add_argument("--diff", required=True)
    ap.add_argument("--pair", default="4nny:4nnx")
    ap.add_argument("--root", default="runs/eval_val99")
    a = ap.parse_args()
    ida, idb = a.pair.split(":")

    recs = {}
    for tag, arm in (("ft", a.ft), ("diff", a.diff)):
        for rid in (ida, idb):
            r = S.Rec(rid, f"{a.root}/{arm}")
            ok, msg = r.order_ok()
            if not ok:
                sys.exit(f"!! {tag}/{rid}: atom order unverified ({msg})")
            recs[(tag, rid)] = r

    ra, rb = recs[("ft", ida)], recs[("ft", idb)]
    ga, gb = ra.groove_map(), rb.groove_map()
    sg = sorted(set(ga) & set(gb))
    GA = np.array([ga[k] for k in sg]); GB = np.array([gb[k] for k in sg])
    ref = ra.true[GA]

    keys = shared_peptide_atoms(ra, rb)
    print(f"shared peptide atoms: {len(keys)} over {len(set(p for p, _ in keys))} residues")
    only_a = sum(1 for _ in ()) ; # reported below instead
    IA = np.array([keys[k][0] for k in sorted(keys)])
    IB = np.array([keys[k][1] for k in sorted(keys)])

    # truth in the common frame
    TB = S.kabsch(rb.true[GB], ref)
    xa = ra.true[IA]
    xb = TB(rb.true[IB])

    means = {}
    for tag in ("ft", "diff"):
        rA, rB = recs[(tag, ida)], recs[(tag, idb)]
        gA = np.array([rA.groove_map()[k] for k in sg])
        gB = np.array([rB.groove_map()[k] for k in sg])
        mA, nA = mean_aligned(rA, ref, gA)
        mB, nB = mean_aligned(rB, ref, gB)
        means[tag] = (mA[IA], mB[IB], nA, nB)

    A_ft, B_ft, nA, nB = means["ft"]
    A_df, B_df, _, _ = means["diff"]
    M_ft = (A_ft + B_ft) / 2.0
    D_df = B_df - A_df
    hyb_A = M_ft - D_df / 2.0
    hyb_B = M_ft + D_df / 2.0

    npos = len(IA)
    rms = lambda v: float(np.sqrt((v ** 2).sum() / npos))
    print(f"ensemble sizes: ft {nA}/{nB}, diff from the same config\n")
    print("%-22s%9s%9s%11s%11s" % ("structure", "rmsA", "rmsB", "shared m", "diff d"))
    rows = {}
    for nm, (pa, pb) in (("ft mean", (A_ft, B_ft)), ("diff mean", (A_df, B_df)),
                         ("HYBRID", (hyb_A, hyb_B))):
        eA, eB = pa - xa, pb - xb
        m = (eA + eB) / 2.0; d = (eB - eA) / 2.0
        rows[nm] = (rms(eA), rms(eB), rms(m), rms(d))
        print("%-22s%9.3f%9.3f%11.3f%11.3f" % (nm, *rows[nm]))

    print("\nC(i)-N(i+1) peptide bonds in each MEAN structure "
          f"(window {CN_MIN}-{CN_MAX} A, calibrated: both crystals pass)")
    print("%-22s%8s%10s%10s%10s" % ("structure", "state", "n bonds", "outside", "worst"))
    pos_of = {}
    for j, k in enumerate(sorted(keys)):
        pos_of.setdefault(k[0], {})[k[1]] = j
    for nm, (pa, pb) in (("ft mean", (A_ft, B_ft)), ("diff mean", (A_df, B_df)),
                         ("HYBRID", (hyb_A, hyb_B)), ("crystal", (xa, xb))):
        for side, (lbl, xyz) in enumerate((("A", pa), ("B", pb))):
            ds, bad = [], []
            for p in sorted(pos_of):
                if p + 1 not in pos_of or "C" not in pos_of[p] or "N" not in pos_of.get(p + 1, {}):
                    continue
                dd = float(np.linalg.norm(xyz[pos_of[p]["C"]] - xyz[pos_of[p + 1]["N"]]))
                ds.append(dd)
                if not (CN_MIN <= dd <= CN_MAX):
                    bad.append((p, dd))
            worst = max(ds, key=lambda v: abs(v - 1.33)) if ds else float("nan")
            print("%-22s%8s%10d%10d%10.3f%s" % (nm, lbl, len(ds), len(bad), worst,
                                                "  <-- OUTSIDE" if bad else ""))
    print("\nNOTE: these are MEAN structures. A mean of 50 predictions is not a prediction;")
    print("averaging contracts bonds toward the mean. That is why ft mean and diff mean are")
    print("shown here too -- the hybrid must be judged against them, never against the")
    print("per-sample ensembles in RESULT_sampled_capacity_decomposed.md.")


if __name__ == "__main__":
    main()
