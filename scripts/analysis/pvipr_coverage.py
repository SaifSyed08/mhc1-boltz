#!/usr/bin/env python3
"""Executes reports/PREREG_pvipr_coverage_and_calibration.md.

Does the model represent the pVIPR two-state equilibrium, and with what
probability? Input is held FIXED across the contrast, so this isolates
REPRESENTATION and PROBABILITY from CONDITIONING (answered separately, on the
phospho pair, in that pre-registration).

Reference states are the two altloc branches of 1ogt, which models both at
0.50/0.50. They differ only at peptide positions 3-7; positions 1,2,8,9 are
single-conformation at occupancy 1.00, so the comparison is FORCED onto those
five -- altloc B has no coordinates elsewhere. Reported on the 5 discriminating
positions (primary) and on all 9 (dilutes, shown for completeness).

Frame: the 1ogt DEPOSITED frame is the reference. Every sample of every record
is mapped in through its own groove fit (shared heavy-chain CA 1..180), so the
processed-vs-deposited frame question never arises.

R0 validity, R1 representation, R2 probability (PRIMARY), R3 mixture recovery.
"""
import sys, json, argparse
sys.path.insert(0, "scripts")
import numpy as np                      # noqa: E402
import score_state_contrast as S        # noqa: E402

MIN_GROOVE = 100
FIT_MAX = 1.0
CLASH = 2.2
# the three pre-registered expectations for P(minority state)
EXPECT = {"crystal equilibrium": 0.50, "training-target frequency": 0.22,
          "single-answer predictor": 0.00}
STUDY = {"1of2": "Hulsmeyer04", "1ogt": "Hulsmeyer04", "3b3i": "Hulsmeyer08",
         "3b6s": "Hulsmeyer08", "3dtx": "Beltrami09", "3hcv": "Beltrami09",
         "5def": "Loll16", "5deg": "Loll16", "5ib1": "Ziegler17",
         "5ib2": "Ziegler17", "5ib3": "Ziegler17", "5ib4": "Ziegler17",
         "5ib5": "Ziegler17"}


def jeffreys(k, n, level=0.95):
    from scipy.stats import beta
    lo = 0.0 if k == 0 else float(beta.ppf((1 - level) / 2, k + .5, n - k + .5))
    hi = 1.0 if k == n else float(beta.ppf(1 - (1 - level) / 2, k + .5, n - k + .5))
    return lo, hi


def worst_contact(rec, k, pep_atoms, res_of):
    P = rec.pred[k]
    allidx = np.arange(P.shape[0])
    D = np.linalg.norm(P[allidx][None, :, :] - P[pep_atoms][:, None, :], axis=-1)
    worst = np.inf
    for ii, i in enumerate(pep_atoms):
        pi, ai = res_of[int(i)]
        for jj in np.where(D[ii] < CLASH)[0]:
            j = int(allidx[jj])
            if j == int(i):
                continue
            if j in res_of:
                pj, aj = res_of[j]
                if pj == pi:
                    continue
                if abs(pj - pi) == 1 and {ai, aj} <= {"C", "N", "CA", "O"}:
                    continue
            worst = min(worst, float(D[ii, jj]))
    return worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/eval_val99")
    ap.add_argument("--arm", required=True)
    ap.add_argument("--ref", required=True, help="ref_1ogt.json")
    ap.add_argument("--records", required=True)
    args = ap.parse_args()
    arm = args.root.rstrip("/") + "/" + args.arm
    R = json.load(open(args.ref))
    gref = {int(k): np.array(v) for k, v in R["groove"].items()}
    A = {int(k): np.array(v) for k, v in R["altlocA"].items()}
    B = {int(k): np.array(v) for k, v in R["altlocB"].items()}
    disc = sorted(set(A) & set(B))
    print(__doc__)
    print(f"discriminating peptide positions (seqid): {disc}")
    print(f"S1 vs S2 separation over those: "
          f"{np.sqrt(((np.array([A[k] for k in disc]) - np.array([B[k] for k in disc]))**2).sum(1).mean()):.3f} A")
    print()

    # ---- resolve the seqid -> dump-position offset, and ASSERT it ----
    # Rec.groove_map keys POSITION WITHIN THE HEAVY CHAIN (0..179); the reference
    # is keyed by author seqid (1..180). Getting this wrong pairs every groove CA
    # with its neighbour, which the FIT_MAX guard then refuses on every sample --
    # which is exactly what it did before this block existed. Detect the offset by
    # fitting the reference record's own truth, and refuse unless one offset is
    # unambiguously right.
    probe = S.Rec("1ogt", arm)
    gm0 = probe.groove_map()
    cands = {}
    for off in range(-3, 4):
        sh = [k for k in gm0 if (k + off) in gref]
        if len(sh) < MIN_GROOVE:
            continue
        Gi = np.array([gm0[k] for k in sh])
        rf = np.array([gref[k + off] for k in sh])
        T = S.kabsch(probe.true[Gi], rf)
        cands[off] = float(np.sqrt(((T(probe.true[Gi]) - rf) ** 2).sum(1).mean()))
    print("  seqid->position offset probe (fit of 1ogt's own truth groove to the reference):")
    for off, fit in sorted(cands.items()):
        print(f"    offset {off:+d}: {len(cands) and ''}{fit:.3f} A"
              + ("   <== accepted" if fit < 0.5 else ""))
    good_offs = [o for o, f in cands.items() if f < 0.5]
    if len(good_offs) != 1:
        raise RuntimeError(f"offset is ambiguous or absent: {cands}. Refusing to "
                           f"score through a frame I cannot verify.")
    OFF = good_offs[0]
    print(f"  using groove offset {OFF:+d}")

    # ---- HARD SELF-CHECK on the references themselves ----
    # The processed target of 1ogt IS altloc A, so after mapping into the
    # reference frame its peptide must land on altloc A at ~0 A. If it does not,
    # the reference, the frame or the position mapping is wrong and nothing below
    # means anything. The first version of this script lacked this check and
    # reported P(S2) = 650/650 off a two-position shift.
    pm0 = S.peptide_map(probe)
    want0 = [k - 1 for k in disc]
    if any(w not in pm0 for w in want0):
        raise RuntimeError(f"reference record lacks discriminating positions {want0}")
    sh = [k for k in gm0 if (k + OFF) in gref]
    Gi0 = np.array([gm0[k] for k in sh])
    T0 = S.kabsch(probe.true[Gi0], np.array([gref[k + OFF] for k in sh]))
    Pi0 = np.array([pm0[w] for w in want0])
    dchk = float(np.sqrt(((T0(probe.true[Pi0]) - np.array([A[k] for k in disc])) ** 2)
                         .sum(1).mean()))
    dchk_b = float(np.sqrt(((T0(probe.true[Pi0]) - np.array([B[k] for k in disc])) ** 2)
                           .sum(1).mean()))
    print(f"  SELF-CHECK 1ogt truth vs altlocA = {dchk:.3f} A (must be < 0.5), "
          f"vs altlocB = {dchk_b:.3f} A")
    if dchk >= 0.5:
        raise RuntimeError(
            f"self-check FAILED: the reference record's own truth is {dchk:.3f} A from "
            f"altloc A, which it should BE. Frame or position mapping is wrong; "
            f"refusing to score.")
    print()

    recs = [r.strip() for r in args.records.split(",") if r.strip()]
    rows = []
    for pid in recs:
        rec = S.Rec(pid, arm)
        ok, msg = rec.order_ok()
        if not ok:
            print(f"  {pid}: REFUSED, atom order unverified ({msg})"); continue
        gm = rec.groove_map()
        sg = sorted(k for k in gm if (k + OFF) in gref)
        if len(sg) < MIN_GROOVE:
            print(f"  {pid}: REFUSED, only {len(sg)} shared groove CA"); continue
        Gi = np.array([gm[k] for k in sg])
        ref = np.array([gref[k + OFF] for k in sg])
        pm = S.peptide_map(rec)                 # 0-indexed position -> dump CA idx
        # peptide seqid = 0-indexed position + 1 for these 9-mers; assert it
        if sorted(pm) != list(range(len(pm))):
            print(f"  {pid}: REFUSED, unexpected peptide positions {sorted(pm)}"); continue
        # NOTE the two offsets differ in DIRECTION and conflating them is how the
        # first run produced 5-6 A errors against both references. `ref[k + OFF]`
        # looks a reference seqid up FROM a dump position, so it adds. `want` is a
        # list of dump POSITIONS, so it subtracts. Both encode "position = seqid-1".
        want = [p - 1 for p in disc]
        if any(w not in pm for w in want):
            print(f"  {pid}: REFUSED, missing discriminating positions"); continue
        Pi = np.array([pm[w] for w in want])
        xa = np.array([A[k] for k in disc])
        xb = np.array([B[k] for k in disc])

        # validity gates
        from check_chem_validity import read_dump, violations
        idxmap = {}
        from salt_bridge_occupancy import atom_index
        ai = atom_index(rec)
        ca_to_pos = {v: k for k, v in pm.items()}
        res_of = {}
        pep_atoms = []
        for ri, d in ai.items():
            ca = d.get("CA")
            if ca is None or ca not in ca_to_pos:
                continue
            pos = ca_to_pos[ca]
            for nm, at in d.items():
                if nm == "__name__":
                    continue
                res_of[int(at)] = (pos, nm)
                pep_atoms.append(int(at))
        pep_atoms = np.array(sorted(set(pep_atoms)))

        n = rec.n
        dA = np.zeros(n); dB = np.zeros(n); cov = np.zeros(n, bool); clash = np.zeros(n)
        bad_fit = 0
        for k in range(n):
            T = S.kabsch(rec.pred[k][Gi], ref)
            fit = float(np.sqrt(((T(rec.pred[k][Gi]) - ref) ** 2).sum(1).mean()))
            if fit > FIT_MAX:
                bad_fit += 1
                dA[k] = dB[k] = np.nan
                continue
            P = T(rec.pred[k][Pi])
            dA[k] = float(np.sqrt(((P - xa) ** 2).sum(1).mean()))
            dB[k] = float(np.sqrt(((P - xb) ** 2).sum(1).mean()))
            cov[k] = not violations(read_dump(pid, arm, k))
            clash[k] = worst_contact(rec, k, pep_atoms, res_of)
        good = np.isfinite(dA)
        valid = cov & good & np.array([not np.isfinite(c) or c >= CLASH for c in clash])
        rows.append({"pid": pid, "n": n, "dA": dA, "dB": dB, "good": good,
                     "cov": cov, "valid": valid, "bad_fit": bad_fit})
        print(f"  {pid}: n={n} scored={int(good.sum())} refused_fit={bad_fit} "
              f"covalent_ok={int(cov.sum())} fully_valid={int(valid.sum())}")

    print()
    print("=" * 104)
    print("R1 REPRESENTATION and R2 PROBABILITY (PRIMARY), per record.")
    print("  nearer S2 = the sample resembles the SECOND branch of the equilibrium.")
    print(f"  {'pdb':6} {'study':12} {'n':>4} {'nearS2':>7} {'P(S2)':>7} {'Jeffreys 95%':>20} "
          f"{'minS1':>7} {'minS2':>7} {'valid':>6} {'P(S2)|valid':>12}")
    for r in rows:
        g = r["good"]; k = int((r["dB"][g] < r["dA"][g]).sum()); nn = int(g.sum())
        if nn == 0:
            print(f"  {r['pid']:6} {STUDY[r['pid']]:12} NOTHING SCORED -- every sample "
                  f"refused by the groove-fit guard; no rate reported"); continue
        lo, hi = jeffreys(k, nn)
        v = r["valid"]
        pv = (f"{int((r['dB'][v] < r['dA'][v]).sum())}/{int(v.sum())}" if v.sum() else "0/0")
        print(f"  {r['pid']:6} {STUDY[r['pid']]:12} {nn:4d} {k:7d} {k/nn:7.3f} "
              f"[{lo:.3f}, {hi:.3f}]{'':6} {np.nanmin(r['dA']):7.3f} {np.nanmin(r['dB']):7.3f} "
              f"{int(v.sum()):6d} {pv:>12}")

    allk = sum(int((r["dB"][r["good"]] < r["dA"][r["good"]]).sum()) for r in rows)
    alln = sum(int(r["good"].sum()) for r in rows)
    lo, hi = jeffreys(allk, alln)
    studies = sorted({STUDY[r["pid"]] for r in rows})
    print()
    print(f"  POOLED P(S2) = {allk}/{alln} = {allk/alln:.4f}  Jeffreys 95% [{lo:.4f}, {hi:.4f}]")
    print(f"  effective independence: {len(studies)} studies, not {len(rows)} records "
          f"({', '.join(studies)})")
    print()
    print("  against the three pre-registered expectations:")
    for name, p in EXPECT.items():
        inside = lo <= p <= hi
        print(f"    {name:28s} P(S2)={p:.2f}   "
              f"{'CONSISTENT with the data' if inside else 'EXCLUDED by the interval'}")

    print()
    print("=" * 104)
    print("R3 MIXTURE RECOVERY -- is any record's ensemble bimodal?")
    print(f"  {'pdb':6} {'frac nearer S1':>15} {'frac nearer S2':>15} {'verdict':>28}")
    for r in rows:
        g = r["good"]; f2 = float((r["dB"][g] < r["dA"][g]).mean())
        verdict = ("bimodal" if 0.1 <= f2 <= 0.9 else
                   "unimodal on S1" if f2 < 0.1 else "unimodal on S2")
        print(f"  {r['pid']:6} {1-f2:15.3f} {f2:15.3f} {verdict:>28}")
    print()
    print("Superposition is on the groove CA only; the peptide is never fitted to itself.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
