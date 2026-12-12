#!/usr/bin/env python3
"""How far is the predicted phosphopeptide from the crystal, in Angstroms?

The question that matters: not burial, not geometry -- distance. Superpose on the
MHC groove frame (the model gets the MHC right, so this is the honest frame), then
measure the peptide and the phosphate directly.

Reports, per arm:
  pep_CA     peptide Ca RMSD           -- the project's headline metric
  pep_all    peptide heavy-atom RMSD
  P_dist     SEP phosphorus displacement, per modified position
  SEP_heavy  SEP heavy-atom RMSD, per modified position

Frame: MHC chain Ca atoms, residues 1-180 (the a1/a2 platform that forms the
groove). Superposing on the peptide itself would hide exactly the error we are
measuring.
"""
from __future__ import annotations
import argparse, pathlib, statistics as st, sys
import gemmi, numpy as np

REPO = pathlib.Path(__file__).resolve().parent.parent
TMPL = "runs/chem_typing_{arm}/{ckpt}/{seq}/boltz_results_{seq}/predictions/{seq}"
ARMS = ("off", "prune", "treatment", "sham")


def polymer(ch):
    return [r for r in ch if r.het_flag != "W" and r.name != "HOH"]


def chains_of(path):
    stt = gemmi.read_structure(str(path))
    stt.setup_entities(); stt.remove_alternative_conformations()
    d = {c.name: polymer(c) for c in stt[0]}
    return {k: v for k, v in d.items() if v}


def split(d):
    pep = min(d, key=lambda k: len(d[k]))
    mhc = max(d, key=lambda k: len(d[k]))
    return d[pep], d[mhc]


def ca(res_list, lo=1, hi=180):
    out = []
    for i, r in enumerate(res_list[:hi], 1):
        if i < lo: continue
        a = r.find_atom("CA", "*")
        if a: out.append([a.pos.x, a.pos.y, a.pos.z])
    return np.asarray(out)


def kabsch(P, Q):
    """Rotation+translation taking P onto Q."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc


def apply(R, t, X):
    return (R @ X.T).T + t


def atoms_named(res, names=None):
    out = {}
    for a in res:
        if a.altloc not in ("", "A", "\0"): continue
        if names is None or a.name in names:
            out[a.name] = np.array([a.pos.x, a.pos.y, a.pos.z])
    return out


def score(pred_path, truth_pep, truth_mhc, positions):
    d = chains_of(pred_path)
    if len(d) < 2: raise ValueError("need >=2 chains")
    pep, mhc = split(d)
    P, Q = ca(mhc), ca(truth_mhc)
    n = min(len(P), len(Q))
    if n < 50: raise ValueError(f"only {n} frame atoms")
    R, t = kabsch(P[:n], Q[:n])
    frame_rmsd = float(np.sqrt((((apply(R, t, P[:n]) - Q[:n]) ** 2).sum(1)).mean()))

    pca, tca = ca(pep, 1, 99), ca(truth_pep, 1, 99)
    m = min(len(pca), len(tca))
    pep_ca = float(np.sqrt((((apply(R, t, pca[:m]) - tca[:m]) ** 2).sum(1)).mean()))

    allp, allt = [], []
    for pr, tr in zip(pep, truth_pep):
        pa, ta = atoms_named(pr), atoms_named(tr)
        for nm in sorted(set(pa) & set(ta)):
            allp.append(pa[nm]); allt.append(ta[nm])
    pep_all = float(np.sqrt((((apply(R, t, np.asarray(allp)) - np.asarray(allt)) ** 2).sum(1)).mean())) if allp else float("nan")

    per = {}
    for pos in positions:
        if pos > len(pep) or pos > len(truth_pep): continue
        pa, ta = atoms_named(pep[pos - 1]), atoms_named(truth_pep[pos - 1])
        shared = sorted(set(pa) & set(ta))
        if not shared: continue
        pm = apply(R, t, np.asarray([pa[k] for k in shared]))
        tm = np.asarray([ta[k] for k in shared])
        rec = {"heavy": float(np.sqrt(((pm - tm) ** 2).sum(1).mean())), "n": len(shared)}
        if "P" in pa and "P" in ta:
            rec["P"] = float(np.linalg.norm(apply(R, t, pa["P"][None])[0] - ta["P"]))
        per[pos] = rec
    return {"frame": frame_rmsd, "pep_ca": pep_ca, "pep_all": pep_all, "per": per}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--truth", default="data/7dyn.cif")
    ap.add_argument("--ckpt", default="pre")
    ap.add_argument("--seq", default="sep4_sep6")
    ap.add_argument("--positions", default="4,6")
    a = ap.parse_args()
    positions = [int(x) for x in a.positions.split(",")]

    tpep, tmhc = split(chains_of(REPO / a.truth))
    print(f"POSE ERROR IN ANGSTROMS vs {a.truth}, frame = MHC Ca 1-180")
    print(f"{a.ckpt}/{a.seq}; peptide {len(tpep)} res, MHC {len(tmhc)} res\n")
    hdr = f"{'arm':10s} {'n':>3s} {'frame':>6s} {'pep_CA':>7s} {'pep_all':>8s}"
    for p in positions: hdr += f" {'P'+str(p)+'_heavy':>10s} {'P'+str(p)+'_Pdist':>10s}"
    print(hdr)
    out = {}
    for arm in ARMS:
        d = REPO / TMPL.format(arm=arm, ckpt=a.ckpt, seq=a.seq)
        files = sorted(list(d.glob("*.pdb")) + list(d.glob("*.cif"))) if d.is_dir() else []
        rows, errs = [], []
        for f in files:
            try: rows.append(score(f, tpep, tmhc, positions))
            except Exception as e: errs.append(f"{f.name}: {e}")
        if not rows:
            print(f"{arm:10s} none ({errs[0] if errs else 'no files'})"); continue
        line = (f"{arm:10s} {len(rows):3d} {st.mean(r['frame'] for r in rows):6.3f} "
                f"{st.mean(r['pep_ca'] for r in rows):7.3f} "
                f"{st.mean(r['pep_all'] for r in rows):8.3f}")
        for p in positions:
            hv = [r["per"][p]["heavy"] for r in rows if p in r["per"]]
            pd = [r["per"][p]["P"] for r in rows if p in r["per"] and "P" in r["per"][p]]
            line += f" {st.mean(hv):10.3f}" if hv else f" {'-':>10s}"
            line += f" {st.mean(pd):10.3f}" if pd else f" {'-':>10s}"
        print(line)
        out[arm] = st.mean(r["pep_ca"] for r in rows)
        if errs: print(f"           ({len(errs)} refused: {errs[0][:60]})")
    if "off" in out and "treatment" in out:
        print(f"\npeptide Ca RMSD: off {out['off']:.3f} -> treatment {out['treatment']:.3f} "
              f"({out['treatment']-out['off']:+.3f} A)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
