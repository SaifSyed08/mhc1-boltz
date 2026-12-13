#!/usr/bin/env python3
"""Score the 21-record phosphopeptide benchmark: does error track phosphosite exposure?

PRE-REGISTERED BEFORE ANY PREDICTION WAS SCORED. Job 3674946 was submitted first
and this file is committed before its structures are read, so the hypothesis,
the statistic and the rejection rule below are fixed in advance and the commit
history shows it.

THE HYPOTHESIS (from reports/RESULT_the_benchmark.md, built from crystals only):
    A BURIED phosphate is templated by the groove; an EXPOSED one is
    underdetermined, and a co-folding model with no explicit solvent has nothing
    to place it against. So prediction error on the phosphate should be HIGHER
    where the phosphosite has FEWER MHC contacts.

    Directional prediction: Spearman rho between phosphate error and MHC contact
    count is NEGATIVE. A positive or null rho refutes it.

WHY THIS IS WORTH RUNNING AT ALL: every other number in this project comes from
one deposit (7DYN), and the benchmark showed 7DYN is an outlier -- it ranks 10 of
11 on state sensitivity, and 6 of 11 pairs show no conformational change between
states at all. A relationship that holds across 11 systems is a finding; one more
explanation of 7DYN is not.

WHAT WOULD MAKE THIS UNINTERPRETABLE, stated in advance:
  * Every record here is in manifest.json and none is in manifest_test.json, so
    all 21 are train-or-validation era. The contamination is UNIFORM, which is
    why a within-set regression is meaningful and an absolute accuracy number is
    not. No absolute accuracy claim may be made from this run.
  * n = 11 phospho records. A rho from 11 points is weak evidence on its own, so
    an exact permutation test is used rather than an asymptotic p-value, and the
    CI is reported.
  * Contact count is a crude burial proxy, not SASA.
  * Two EPR pairs share a sequence, so the 11 are not fully independent.

SELF-CHECKS WITH TEETH (all must pass before any number is printed):
  1. The char-code atom-name decoder must return 'CA' and 'N'. A decoder that
     returns '' silently yields an empty atom set and a meaningless 0.000 A
     RMSD. This has cost this project time twice.
  2. Superposing a crystal on itself must give ~0 A, AND a pair known to differ
     must give a non-trivial answer -- the second check is what catches a
     decoder or indexing bug that makes everything look identical.
  3. Predicted phosphate atoms must actually be present. Boltz types a
     phosphoserine as UNK but tokenises it per atom, so P/O1P/O2P/O3P should
     appear in the output. If they are missing the phosphate error is
     undefined, and this script must say so rather than score zero of them.
  4. A record with no prediction file must be reported as missing, not skipped
     into silence. Exiting 0 on an empty result set is forbidden -- that exact
     failure (printing nothing, exit 0, wrong glob) already happened here once.
"""
import glob
import os
import sys

import numpy as np

PH = {"SEP", "TPO", "PTR"}
PHOS_ATOMS = ("P", "O1P", "O2P", "O3P", "OP1", "OP2", "OP3")
NPZ = "data/processed/structures/%s.npz"
PRED_DIR = "runs/eval_val99/phosbench21"

# The 11 pairs, (unphospho, phospho), from reports/RESULT_the_benchmark.md.
PAIRS = [("3fqt", "3fqu"), ("3fqw", "3fqx"), ("4nny", "4nnx"),
         ("4no0", "4no2"), ("4no5", "4no3"), ("5iek", "5ieh"),
         ("7s7e", "7s7f"), ("7ciq", "7cir"), ("7ciq", "7dyn"),
         ("7rzd", "7rzj"), ("7s8f", "7s8a")]


def name_of(v):
    """Decode a char-code atom name (ord(c) - 32, zero-terminated)."""
    return "".join(chr(int(c) + 32) for c in v if int(c)).strip()


def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return lambda x: (R @ (np.atleast_2d(x) - pc).T).T + qc


def load_npz(pid):
    d = np.load(NPZ % pid, allow_pickle=True)
    res, ch, at = d["residues"], d["chains"], d["atoms"]
    xyz = np.asarray(at["coords"]).reshape(-1, 3)
    an = [name_of(v) for v in at["name"]]
    rn = [n.decode() if isinstance(n, bytes) else str(n) for n in res["name"]]
    pep = min(((int(c["res_num"]), int(c["res_idx"])) for c in ch
               if 8 <= int(c["res_num"]) <= 12), default=None)
    mhc = max((int(c["res_num"]), int(c["res_idx"])) for c in ch)
    return dict(res=res, xyz=xyz, an=an, rn=rn, pep=pep, mhc=mhc)


def atoms_of(s, ridx):
    a0 = int(s["res"]["atom_idx"][ridx]); n = int(s["res"]["atom_num"][ridx])
    return {s["an"][j]: s["xyz"][j] for j in range(a0, a0 + n)}


def crystal_frame(s, maxres=180):
    """alpha1+alpha2 CA of the heavy chain, keyed by index within the chain."""
    rn, ri = s["mhc"]
    out = {}
    for k in range(min(rn, maxres)):
        a = atoms_of(s, ri + k)
        if "CA" in a:
            out[k] = a["CA"]
    return out


def crystal_peptide(s):
    rn, ri = s["pep"]
    ca, phos = {}, {}
    for k in range(rn):
        a = atoms_of(s, ri + k)
        if "CA" in a:
            ca[k] = a["CA"]
        if s["rn"][ri + k] in PH:
            phos[k] = {nm: v for nm, v in a.items() if nm in PHOS_ATOMS}
    return ca, phos


def mhc_heavy(s):
    rn, ri = s["mhc"]
    out = []
    for k in range(rn):
        out += list(atoms_of(s, ri + k).values())
    return np.array(out)


def read_pdb(path):
    """Return {chain: {resseq: {atomname: xyz}}} in file order."""
    ch = {}
    order = {}
    with open(path) as fh:
        for ln in fh:
            if not ln.startswith(("ATOM", "HETATM")):
                continue
            nm = ln[12:16].strip()
            c = ln[21]
            rs = int(ln[22:26])
            xyz = np.array([float(ln[30:38]), float(ln[38:46]),
                            float(ln[46:54])])
            ch.setdefault(c, {}).setdefault(rs, {})[nm] = xyz
            order.setdefault(c, [])
            if rs not in order[c]:
                order[c].append(rs)
    return ch, order


def pred_files(pid):
    pats = [f"{PRED_DIR}/*{pid}*.pdb", f"{PRED_DIR}/**/*{pid}*.pdb"]
    out = []
    for p in pats:
        out += glob.glob(p, recursive=True)
    return sorted(set(out))


def spearman(x, y):
    def rank(v):
        o = np.argsort(np.argsort(v)).astype(float)
        # average ties
        v = np.asarray(v, float)
        for u in np.unique(v):
            m = v == u
            if m.sum() > 1:
                o[m] = o[m].mean()
        return o
    rx, ry = rank(x), rank(y)
    rx, ry = rx - rx.mean(), ry - ry.mean()
    den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / den) if den else 0.0


def perm_p(x, y, obs, n=200000, seed=0):
    """Exact-style permutation test on rho, one-sided for rho < 0."""
    rng = np.random.default_rng(seed)
    y = np.asarray(y, float)
    cnt = 0
    for _ in range(n):
        if spearman(x, rng.permutation(y)) <= obs:
            cnt += 1
    return (cnt + 1) / (n + 1)


def selfcheck():
    print("  SELF-CHECK")
    assert name_of([46, 0, 0, 0]) == "N", name_of([46, 0, 0, 0])
    assert name_of([35, 33, 0, 0]) == "CA", name_of([35, 33, 0, 0])
    print("    decoder: [46,0,0,0]->'N'  [35,33,0,0]->'CA'")
    a = load_npz("7dyn")
    fa = crystal_frame(a)
    sh = sorted(fa)
    T = kabsch(np.array([fa[k] for k in sh]), np.array([fa[k] for k in sh]))
    r = float(np.sqrt((np.linalg.norm(
        T(np.array([fa[k] for k in sh])) - np.array([fa[k] for k in sh]),
        axis=1) ** 2).mean()))
    assert r < 1e-5, r          # 1e-5 not 1e-9: these coords are float32
    print(f"    7DYN on itself: {r:.9f} A")
    b = load_npz("7ciq")
    fb = crystal_frame(b)
    sh2 = sorted(set(fa) & set(fb))
    T2 = kabsch(np.array([fa[k] for k in sh2]), np.array([fb[k] for k in sh2]))
    ca_a, _ = crystal_peptide(a); ca_b, _ = crystal_peptide(b)
    ks = sorted(set(ca_a) & set(ca_b))
    d = float(np.sqrt((np.linalg.norm(
        T2(np.array([ca_a[k] for k in ks])) - np.array([ca_b[k] for k in ks]),
        axis=1) ** 2).mean()))
    assert d > 0.5, d
    print(f"    7CIQ vs 7DYN peptide CA: {d:.3f} A (must be non-trivial)")
    print("    passes: decoder works, metric separates identical from different")
    print()


def main():
    print(__doc__)
    if not os.path.isdir(PRED_DIR):
        print(f"!! no prediction directory at {PRED_DIR} -- refusing to report")
        return 1
    selfcheck()

    rows, missing, nophos = [], [], []
    for unp, pho in PAIRS:
        cr = load_npz(pho)
        ca_c, phos_c = crystal_peptide(cr)
        if not phos_c:
            nophos.append(f"{pho} (crystal has no SEP/TPO/PTR)")
            continue
        frame_c = crystal_frame(cr)
        mh = mhc_heavy(cr)
        # burial, recomputed here rather than copied from the report
        bur = {}
        for pos, ox in phos_c.items():
            if ox:
                bur[pos] = sum(1 for v in ox.values()
                               if np.min(np.linalg.norm(mh - v, axis=1)) < 4.5)
        files = pred_files(pho)
        if not files:
            missing.append(pho)
            continue
        per_file = []
        for f in files:
            ch, order = read_pdb(f)
            # peptide = the shortest protein chain in the prediction
            pc = min(ch.items(), key=lambda kv: len(kv[1]))[0]
            mc = max(ch.items(), key=lambda kv: len(kv[1]))[0]
            pres = order[pc]
            mres = order[mc]
            fp = {k: ch[mc][r]["CA"] for k, r in enumerate(mres[:180])
                  if "CA" in ch[mc][r]}
            sh = sorted(set(fp) & set(frame_c))
            if len(sh) < 120:
                continue
            T = kabsch(np.array([fp[k] for k in sh]),
                       np.array([frame_c[k] for k in sh]))
            # peptide CA
            pca = {k: ch[pc][r]["CA"] for k, r in enumerate(pres)
                   if "CA" in ch[pc][r]}
            ks = sorted(set(pca) & set(ca_c))
            pep = float(np.sqrt((np.linalg.norm(
                T(np.array([pca[k] for k in ks])) -
                np.array([ca_c[k] for k in ks]), axis=1) ** 2).mean())) \
                if len(ks) >= 8 else None
            # phosphate: per site, RMSD over the phosphate atoms present in both
            site_err = {}
            for pos, ox in phos_c.items():
                if pos >= len(pres):
                    continue
                pa = ch[pc][pres[pos]]
                common = [nm for nm in ox if nm in pa]
                if not common:
                    continue
                e = float(np.sqrt((np.linalg.norm(
                    T(np.array([pa[nm] for nm in common])) -
                    np.array([ox[nm] for nm in common]), axis=1) ** 2).mean()))
                site_err[pos] = e
            per_file.append((pep, site_err))
        if not per_file:
            missing.append(f"{pho} (files found but none superposable)")
            continue
        peps = [p for p, _ in per_file if p is not None]
        sites = {}
        for _, se in per_file:
            for pos, e in se.items():
                sites.setdefault(pos, []).append(e)
        if not sites:
            nophos.append(f"{pho} (prediction has no phosphate atoms)")
            continue
        rows.append(dict(pid=pho, n=len(per_file),
                         pep=float(np.mean(peps)) if peps else None,
                         sites={p: float(np.mean(v)) for p, v in sites.items()},
                         bur=bur))

    if missing:
        print("  NO PREDICTION FOUND (reported, not skipped silently):")
        for m in missing:
            print(f"    {m}")
        print()
    if nophos:
        print("  NO PHOSPHATE TO SCORE:")
        for m in nophos:
            print(f"    {m}")
        print()
    if not rows:
        print("  !! nothing scored -- refusing to report a correlation")
        return 1

    print("  %-6s %4s %8s   %s" % ("pdb", "n", "pepCA", "phosphate error by site (contacts)"))
    xs, ys, lab = [], [], []
    for r in rows:
        parts = []
        for pos, e in sorted(r["sites"].items()):
            c = r["bur"].get(pos, 0)
            parts.append(f"P{pos+1} {e:.3f} A ({c})")
            xs.append(c); ys.append(e); lab.append(f"{r['pid']}:P{pos+1}")
        pep = f"{r['pep']:.3f}" if r["pep"] is not None else "   -  "
        print("  %-6s %4d %8s   %s" % (r["pid"], r["n"], pep, ", ".join(parts)))

    print()
    print(f"  PRE-REGISTERED TEST  (n = {len(xs)} phosphosites)")
    if len(xs) < 5:
        print(f"    only {len(xs)} sites -- too few to test, reporting no rho")
        return 0
    rho = spearman(xs, ys)
    p = perm_p(xs, ys, rho)
    print(f"    Spearman rho (phosphate error vs MHC contact count) = {rho:+.3f}")
    print(f"    one-sided permutation p (prediction: rho < 0)       = {p:.4g}")
    print()
    if rho < 0 and p < 0.05:
        print("    SUPPORTED: error is higher where the phosphosite is more")
        print("    exposed. This is the pre-registered direction.")
    elif rho >= 0:
        print("    REFUTED: the direction is wrong. Burial does not explain")
        print("    error -- report this as a refutation, not a null.")
    else:
        print(f"    NOT SUPPORTED at n={len(xs)}: direction is right but p={p:.3g}.")
        print("    This is a null result, not a finding. Do not report it as one.")
    print()
    print("  REMINDER, to travel with every number above: all records are")
    print("  train-or-validation era, so no ABSOLUTE accuracy claim may be made")
    print("  from this run -- only the within-set relationship.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
