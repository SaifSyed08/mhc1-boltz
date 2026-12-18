#!/usr/bin/env python3
"""pVIPR 2x3 factorial: displacement VECTORS, directional agreement, magnitude recovery.

Nearest-state agreement is not enough to claim the model reproduces the experimental
receptor-modification interaction, so this scores the change itself. For each subtype
the modification-induced displacement is a 9x3 vector field, measured the same way in
the crystals and in the predictions, and compared by cosine (direction) and norm ratio
(magnitude). The interaction is the difference of those two fields between subtypes --
the quantity Beltrami 2008 (PMID 18650441, doi:10.1074/jbc.M802818200) reports.

References come from data/processed/pvipr_reference_states.json, built by
pvipr_reference_states.py from the deposits, so this script needs no gemmi (which is
not installed in the LS6 venv) and every record is scored against ITS OWN crystal.

Offsets: groove lookup ADDS the detected offset (reference seqid from a dump position);
peptide lookup SUBTRACTS 1 (dump position from a seqid). Conflating them once produced
5-6 A errors against both references and a fake P(S2)=1.000, so the self-check below is
mandatory: 1ogt's own truth must land on its own altloc A.
"""
import sys, json, argparse
import os
_R = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(_R, "scripts"))
sys.path.insert(0, os.path.join(_R, "scripts", "analysis"))
import numpy as np
import score_state_contrast as S

MIN_GROOVE, FIT_MAX, CLASH = 100, 1.0, 2.2
UNMOD_REF = {"B*2705": "1ogt", "B*2709": "1of2"}   # within-subtype unmodified baseline


def aligned(rec, gref, OFF, npos=9):
    """Return (n,npos,3) peptide CA in the 1ogt groove frame, NaN where the fit refuses,
    plus the record's own truth in the same frame."""
    gm = rec.groove_map()
    sg = sorted(k for k in gm if (k + OFF) in gref)
    if len(sg) < MIN_GROOVE:
        return None, None, f"only {len(sg)} shared groove CA"
    Gi = np.array([gm[k] for k in sg]); ref = np.array([gref[k + OFF] for k in sg])
    pm = S.peptide_map(rec)
    if sorted(pm) != list(range(npos)):
        return None, None, f"unexpected peptide positions {sorted(pm)}"
    Pi = np.array([pm[p] for p in range(npos)])      # position p -> dump CA index
    T0 = S.kabsch(rec.true[Gi], ref)
    truth = T0(rec.true[Pi])
    out = np.full((rec.n, npos, 3), np.nan)
    for k in range(rec.n):
        T = S.kabsch(rec.pred[k][Gi], ref)
        if float(np.sqrt(((T(rec.pred[k][Gi]) - ref) ** 2).sum(1).mean())) > FIT_MAX:
            continue
        out[k] = T(rec.pred[k][Pi])
    return out, truth, None


def rmsd(a, b):
    return float(np.sqrt(((np.asarray(a) - np.asarray(b)) ** 2).sum(-1).mean(-1)))


def cos_mag(dp, de):
    """Directional agreement and magnitude recovery between two 9x3 displacement fields."""
    a, b = np.asarray(dp).ravel(), np.asarray(de).ravel()
    c = float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-12))
    return c, float(np.linalg.norm(a) / (np.linalg.norm(b) + 1e-12))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", required=True)
    ap.add_argument("--ref", default="data/processed/pvipr_reference_states.json")
    ap.add_argument("--records", required=True)
    a = ap.parse_args()

    R = json.load(open(a.ref))
    gref = {int(k): np.array(v) for k, v in R["groove_ref_1ogt"].items()}
    CR = R["records"]

    probe = S.Rec("1ogt", a.arm)
    gm0 = probe.groove_map()
    # CHOOSE THE OFFSET BY FIT, NOT BY COUNT. groove_map keys are positions 0..179 and
    # the reference is keyed by seqid 1..276, so MANY offsets clear MIN_GROOVE purely by
    # range overlap: +1 gives 180 shared CA and -3 gives 176. An MHC groove is mostly
    # helix and sheet, so even a 3-residue register shift superposes well enough to drag
    # the peptide to within 0.27 A of the right answer -- which is exactly what the
    # count-based choice did here, and why a peptide-only self-check is not sufficient.
    cands = []
    for o in range(-5, 6):
        sh = [k for k in gm0 if (k + o) in gref]
        if len(sh) < MIN_GROOVE: continue
        Gi = np.array([gm0[k] for k in sh]); rf = np.array([gref[k + o] for k in sh])
        T = S.kabsch(probe.true[Gi], rf)
        cands.append((float(np.sqrt(((T(probe.true[Gi]) - rf) ** 2).sum(1).mean())), o, len(sh)))
    if not cands:
        raise RuntimeError("no groove offset gives enough shared CA")
    cands.sort()
    print("groove offset candidates (fit, offset, shared CA):")
    for f, o, n in cands: print(f"   {f:7.3f}  {o:+d}  {n}")
    fit0, OFF, nsh = cands[0]
    if fit0 >= 0.5:
        raise RuntimeError(f"best groove fit is {fit0:.3f} A at offset {OFF:+d}; no offset "
                           "aligns the receptor. Refusing to score.")
    if len(cands) > 1 and cands[1][0] < fit0 * 3:
        raise RuntimeError(f"groove offset is ambiguous: {OFF:+d} fits {fit0:.3f} A but "
                           f"{cands[1][1]:+d} fits {cands[1][0]:.3f} A. Refusing to score.")
    print(f"using offset {OFF:+d}: groove fit {fit0:.3f} A on {nsh} CA")

    P, truth, err = aligned(probe, gref, OFF)
    if err: raise RuntimeError(f"1ogt probe refused: {err}")
    d_self = rmsd(truth, CR["1ogt"]["altloc_A"])
    print(f"SELF-CHECK 1ogt truth vs its own altloc A = {d_self:.3f} A (must be < 0.5)")
    if d_self >= 0.5:
        raise RuntimeError(f"self-check FAILED at {d_self:.3f} A: the reference record's "
                           "own truth must BE its own altloc A. Mapping is wrong; refusing.")

    recs = [r.strip() for r in a.records.split(",") if r.strip()]
    E = {}
    print(f"\n{'pdb':6s}{'subtype':9s}{'mod':7s}{'n':4s}{'fit_ok':7s}{'minOwn':7s}"
          f"{'meanOwn':8s}{'minB':6s}{'valid':6s}  own-crystal recovery")
    for pid in recs:
        rec = S.Rec(pid, a.arm)
        ok, msg = rec.order_ok()
        if not ok: print(f"  {pid}: REFUSED, atom order unverified ({msg})"); continue
        Pc, truth, err = aligned(rec, gref, OFF)
        if err: print(f"  {pid}: REFUSED, {err}"); continue
        good = ~np.isnan(Pc[:, 0, 0])
        xa = np.array(CR[pid]["altloc_A"])
        xb = np.array(CR[pid]["altloc_B"]) if CR[pid]["altloc_B"] else None
        dA = np.array([rmsd(Pc[k], xa) if good[k] else np.nan for k in range(rec.n)])
        dB = (np.array([rmsd(Pc[k], xb) if good[k] else np.nan for k in range(rec.n)])
              if xb is not None else None)
        # physical validity: covalent gate AND no non-bonded contact < CLASH
        from check_chem_validity import read_dump, violations
        nv = 0
        for k in range(rec.n):
            try:
                st = read_dump(pid, a.arm, k)
            except Exception as ex:
                if k == 0: print(f"    [{pid}] validity unavailable: {type(ex).__name__}: {ex}")
                break
            if not violations(st): nv += 1
        E[pid] = dict(P=Pc, good=good, dA=dA, dB=dB,
                      sub=CR[pid]["subtype"], mod=CR[pid]["modification"],
                      mean=np.nanmean(Pc[good], axis=0) if good.any() else None)
        print(f"  {pid:6s}{CR[pid]['subtype']:9s}{CR[pid]['modification']:7s}"
              f"{rec.n:<4d}{int(good.sum()):<7d}{np.nanmin(dA):<7.3f}"
              f"{np.nanmean(dA):<8.3f}"
              f"{(f'{np.nanmin(dB):.3f}' if dB is not None else '  -  '):6s}"
              f"{nv:<6d}")

    # ---- continuous distribution, BEFORE any bimodality claim --------------
    S1 = np.array(CR["1ogt"]["altloc_A"]); S2 = np.array(CR["5ib1"]["altloc_A"])
    print(f"\ncontinuous delta = rmsd(S1) - rmsd(S2), S1/S2 separated by {rmsd(S1,S2):.2f} A")
    print(f"{'pdb':6s}{'mod':7s}{'q05':7s}{'q25':7s}{'med':7s}{'q75':7s}{'q95':7s}"
          f"{'frac<0':7s} shape")
    for pid, e in E.items():
        g = e["good"]
        if not g.any(): continue
        d = np.array([rmsd(e["P"][k], S1) - rmsd(e["P"][k], S2) for k in np.where(g)[0]])
        q = np.percentile(d, [5, 25, 50, 75, 95])
        # a gap test, not an assertion of bimodality: largest gap between sorted
        # neighbours relative to the spread
        sd = np.sort(d); gap = float(np.max(np.diff(sd))) if len(sd) > 1 else 0.0
        shape = f"maxgap {gap:.2f} ({gap/(sd[-1]-sd[0]+1e-9)*100:.0f}% of range)"
        print(f"  {pid:6s}{e['mod']:7s}" + "".join(f"{v:<7.2f}" for v in q)
              + f"{float((d<0).mean()):<7.2f} {shape}")

    # ---- displacement vectors: experiment vs prediction --------------------
    print("\nMODIFICATION-INDUCED DISPLACEMENT, within subtype "
          "(cos = direction, |p|/|e| = magnitude recovery)")
    print(f"{'subtype':9s}{'mod':7s}{'|exp|':7s}{'|pred|':8s}{'cos':7s}{'mag':6s}  per-residue cos")
    fields = {}
    for pid, e in E.items():
        if e["mod"] == "unmod" or e["sub"] not in UNMOD_REF: continue
        base = UNMOD_REF[e["sub"]]
        if base not in E or E[base]["mean"] is None or e["mean"] is None: continue
        de = np.array(CR[pid]["altloc_A"]) - np.array(CR[base]["altloc_A"])
        dp = e["mean"] - E[base]["mean"]
        c, m = cos_mag(dp, de)
        pr = [float(dp[i] @ de[i] / (np.linalg.norm(dp[i])*np.linalg.norm(de[i]) + 1e-12))
              for i in range(9)]
        fields[(e["sub"], e["mod"])] = (dp, de)
        print(f"  {e['sub']:9s}{e['mod']:7s}{np.linalg.norm(de):<7.2f}"
              f"{np.linalg.norm(dp):<8.2f}{c:<7.3f}{m:<6.2f}  "
              + " ".join(f"{v:+.2f}" for v in pr))

    print("\nTHE INTERACTION  (2709 response) - (2705 response), per modification")
    for mod in ("mono", "di"):
        k9, k5 = ("B*2709", mod), ("B*2705", mod)
        if k9 not in fields or k5 not in fields:
            print(f"  {mod}: missing a cell"); continue
        ie = fields[k9][1] - fields[k5][1]
        ip = fields[k9][0] - fields[k5][0]
        c, m = cos_mag(ip, ie)
        print(f"  {mod:5s} |exp_interaction| {np.linalg.norm(ie):5.2f}  "
              f"|pred_interaction| {np.linalg.norm(ip):5.2f}  cos {c:+.3f}  mag {m:.2f}")


if __name__ == "__main__":
    main()
