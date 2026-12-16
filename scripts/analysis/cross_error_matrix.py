#!/usr/bin/env python3
"""Cross-error matrix: does the model collapse both states onto one conformation?

For a pair (A,B) every prediction is scored against BOTH truths in ONE common frame:

    e[A->A] = |pred_A - truth_A|     e[A->B] = |pred_A - truth_B|
    e[B->A] = |pred_B - truth_A|     e[B->B] = |pred_B - truth_B|

COLLAPSE signature: both inputs land nearer the SAME truth, i.e. e[A->B] < e[A->A]
and e[B->B] < e[B->A]. Then the model produces the B-like pose whatever the input
says, and its apparent accuracy on B is not a response to the input.

RESPONSE signature: the diagonal wins -- e[A->A] < e[A->B] and e[B->B] < e[B->A].

The off-diagonal needs no new sampling and makes no assumption about direction,
and unlike `recovery` or `proj` it cannot come out positive while the model is
wrong: it is a distance to a deposited structure.

MIN over samples answers the second question: is the missing conformation ever
drawn at all? If min_k e[A->A] stays near mean_k e[A->A] the basin is never
visited and no rescorer can reach it. If it drops toward e[B->B], the pose IS
generated and the failure is selection, not generation.

Frame convention matches score_state_contrast.py exactly: shared groove CA,
ref = A's truth groove, every sample mapped in through its own groove fit.
"""
import sys
import argparse

sys.path.insert(0, "scripts")
import numpy as np                      # noqa: E402
import score_state_contrast as S        # noqa: E402


def matrix(arm, a, b):
    ra, rb = S.Rec(a, arm), S.Rec(b, arm)
    for r in (ra, rb):
        ok, msg = r.order_ok()
        if not ok:
            raise RuntimeError(f"{r.pid}: atom order unverified ({msg})")

    ga, gb = ra.groove_map(), rb.groove_map()
    sg = sorted(set(ga) & set(gb))
    if len(sg) < S.MIN_GROOVE:
        raise RuntimeError(f"only {len(sg)} shared groove CA (need {S.MIN_GROOVE})")
    GA = np.array([ga[k] for k in sg])
    GB = np.array([gb[k] for k in sg])
    ref = ra.true[GA]
    TB = S.kabsch(rb.true[GB], ref)

    pa, pb = S.peptide_map(ra), S.peptide_map(rb)
    sp = sorted(set(pa) & set(pb))
    if len(sp) < 5:
        raise RuntimeError(f"only {len(sp)} shared peptide CA")
    PA = np.array([pa[k] for k in sp])
    PB = np.array([pb[k] for k in sp])

    xa = ra.true[PA]                 # truth A, already in the frame
    xb = TB(rb.true[PB])             # truth B, mapped into the SAME frame

    na, nb = len(ra.pred), len(rb.pred)
    if na != nb:
        raise RuntimeError(f"UNEQUAL SAMPLES {a}={na} {b}={nb}; refusing to pair")
    n = na

    def mapped(r, Gi, Pi):
        return np.stack([S.kabsch(r.pred[k][Gi], ref)(r.pred[k][Pi])
                         for k in range(n)])

    Pa, Pb = mapped(ra, GA, PA), mapped(rb, GB, PB)

    def errs(P, x):
        return np.array([float(S.rmsd(P[k], x)) for k in range(n)])

    return {"n": n, "n_pos": len(sp), "d_xtal": float(S.rmsd(xb, xa)),
            "AA": errs(Pa, xa), "AB": errs(Pa, xb),
            "BA": errs(Pb, xa), "BB": errs(Pb, xb)}


def verdict(AA, AB, BA, BB):
    if AA < AB and BB < BA:
        return "DIAGONAL (responds)"
    if AB < AA and BB < BA:
        return "COLLAPSE onto B"
    if AA < AB and BA < BB:
        return "COLLAPSE onto A"
    return "mixed"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--arm", required=True)
    ap.add_argument("--pairs", required=True, help="a:b,c:d  (A first, B second)")
    args = ap.parse_args()
    arm = args.root.rstrip("/") + "/" + args.arm

    print(__doc__)
    print(f"arm = {args.arm}")
    hdr = (f"{'pair':14s} {'n':>3s} {'|D|xtal':>8s} | {'A->A':>7s} {'A->B':>7s} "
           f"{'B->A':>7s} {'B->B':>7s} | {'minA->A':>8s} {'minB->B':>8s}  verdict")
    print(hdr)
    for spec in args.pairs.split(","):
        x, y = spec.split(":")
        try:
            m = matrix(arm, x, y)
        except Exception as exc:                                  # noqa: BLE001
            print(f"{spec:14s} REFUSED: {exc}")
            continue
        AA, AB, BA, BB = (float(m[k].mean()) for k in ("AA", "AB", "BA", "BB"))
        print(f"{spec:14s} {m['n']:3d} {m['d_xtal']:8.3f} | "
              f"{AA:7.3f} {AB:7.3f} {BA:7.3f} {BB:7.3f} | "
              f"{m['AA'].min():8.3f} {m['BB'].min():8.3f}  "
              f"{verdict(AA, AB, BA, BB)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
