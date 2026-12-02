"""Which deposited conformer does the model predict?

Until now this could only be inferred. err(7cir) ~= d(7dyn,7cir) follows from the
triangle inequality once the prediction is near 7dyn, so it was not evidence,
and the one informative number, err(7dyn), is measured on 8 of 10 positions
because the eval drops modified residues, including P6 where the conformers
differ most.

With predicted coordinates the test is direct: take ONE prediction and score it
against ALL THREE deposited structures on ONE common set of positions. No
coverage confound, no triangle-inequality circularity.

Atom order in coords.npz is the tokenizer's walk over unmasked chains, residues
and atoms, which is reconstructed here from the local npz. The reconstruction is
asserted against the array length before anything is reported.

Usage:
    python scripts/which_conformer.py                 # the RRFSRSPIRR family
    python scripts/which_conformer.py 7ow4 7ow6 7pb2  # any set of records

Records given on the command line are grouped by peptide sequence (a
phosphopeptide and its unmodified twin count as one peptide), and each group
with more than one member is tested separately.
"""
import json
import pathlib
import sys

import numpy as np

REPO = pathlib.Path(__file__).resolve().parent.parent
DUMP = pathlib.Path.home() / "mhc1-eval-pull" / "coords"

_ann = json.loads((REPO / "data/annotated_entities.json").read_text())
SEQ = {}
for _k, _v in _ann.items():
    for _e in _v.get("entities", []):
        if _e.get("role") == "PEPTIDE":
            SEQ[_k.lower()] = (_e.get("seq") or "").replace("X", "?")
            break

REQ = [a.lower() for a in sys.argv[1:]] or ["7ciq", "7cir", "7dyn"]
GROUPS = {}
for _r in REQ:
    GROUPS.setdefault(SEQ.get(_r, _r), []).append(_r)
GROUPS = {s: v for s, v in GROUPS.items() if len(v) > 1}
if not GROUPS:
    raise SystemExit("need at least two records sharing a peptide sequence")
FAM = None  # set per group below


def nm(a):
    return "".join(chr(c + 32) for c in a if c > 0).strip()


def walk(rid):
    """Atom order as the tokenizer sees it, plus per-atom (chain, respos, name)."""
    z = np.load(REPO / "data/processed/structures" / f"{rid}.npz", allow_pickle=True)
    at, res, ch, mask = z["atoms"], z["residues"], z["chains"], z["mask"]
    order, meta = [], []
    for ci, c in enumerate(ch):
        if not mask[ci]:
            continue
        r0, rn = int(c["res_idx"]), int(c["res_num"])
        for rpos, r in enumerate(res[r0:r0 + rn]):
            a0, an = int(r["atom_idx"]), int(r["atom_num"])
            for k in range(a0, a0 + an):
                order.append(k)
                meta.append((ci, rpos, nm(at[k]["name"]), str(r["name"]),
                             int(r["is_present"]), int(at[k]["is_present"]),
                             int(c["mol_type"]), rn))
    return np.array(order), meta, z


def kab(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, _, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    Dm = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ Dm @ U.T
    return R, qc - R @ pc


def analyse(FAM, label):
    D = {}
    for rid in FAM:
        d = np.load(DUMP / f"{rid}.coords.npz", allow_pickle=True)
        order, meta, z = walk(rid)
        ok = len(order) == len(d["true"])
        print(f"{rid}: dumped {len(d['true'])} atoms, reconstructed {len(order)} -> "
              f"{'MATCH' if ok else 'MISMATCH, aborting'}")
        if not ok:
            raise SystemExit(1)
        # truth from the dump should equal the npz coords for resolved atoms
        npz_xyz = z["atoms"]["coords"][order].astype(float)
        res_m = d["resolved"].astype(bool)
        # The batch applies a random rigid augmentation, so the RAW per-atom
        # deviation is tens of angstroms by construction and means nothing. The
        # check that the atom ordering is right is the residual AFTER superposition,
        # with a proper rotation. An earlier version printed the raw deviation and
        # called it "should be ~0", which was alarming and wrong.
        tru = d["true"][res_m].astype(float)
        Rv, tv = kab(npz_xyz[res_m], tru)
        resid = float(np.sqrt((np.linalg.norm(
            (npz_xyz[res_m] @ Rv.T + tv) - tru, axis=1) ** 2).mean()))
        print(f"       atom order check: residual after superposition "
              f"{resid:.5f} A, det {np.linalg.det(Rv):+.3f} "
              f"(raw per-atom deviation is large by design: rigid augmentation)")
        if resid > 0.01 or np.linalg.det(Rv) < 0:
            raise SystemExit(f"{rid}: atom order reconstruction failed")
        # peptide chain = shortest protein chain
        prot = {}
        for i, m in enumerate(meta):
            if m[6] == 0:
                prot.setdefault(m[0], m[7])
        pep_ci = min(prot, key=lambda c: prot[c])
        pepca = {m[1]: i for i, m in enumerate(meta)
                 if m[0] == pep_ci and m[2] == "CA" and m[4] and m[5]}
        D[rid] = {"pred": d["pred"], "true": d["true"], "pepca": pepca,
                  "resolved": res_m, "meta": meta, "pep_ci": pep_ci,
                  "groove": [i for i, m in enumerate(meta)
                             if m[0] != pep_ci and m[6] == 0 and m[2] == "CA"
                             and m[4] and m[5]][:180]}
        print(f"       peptide chain {pep_ci}, CA at positions "
              f"{sorted(k+1 for k in pepca)}")

    COMMON = sorted(set.intersection(*[set(D[r]["pepca"]) for r in FAM]))
    print(f"\ncommon peptide positions across all entries: {[k+1 for k in COMMON]}")
    print("(this is the set every number below uses, so coverage is identical)")

    print("\n" + "=" * 76)
    print("TRUTH vs TRUTH, shape only, on the common set")
    print("=" * 76)
    for i in range(len(FAM)):
        for j in range(i + 1, len(FAM)):
            a, b = FAM[i], FAM[j]
            P = np.array([D[a]["true"][D[a]["pepca"][k]] for k in COMMON])
            Q = np.array([D[b]["true"][D[b]["pepca"][k]] for k in COMMON])
            R, t = kab(P, Q)
            print(f"  {a} vs {b}: {np.sqrt((np.linalg.norm((P@R.T+t)-Q,axis=1)**2).mean()):.2f} A")

    print("\n" + "=" * 76)
    print("EACH PREDICTION vs EVERY TRUTH, shape only, same common set")
    print("Row = which record was predicted. Column = which truth it is scored on.")
    print("=" * 76)
    hdr = "  %-22s" % "prediction" + "".join(f"{('truth ' + r):>14s}" for r in FAM)
    print(hdr)
    for src in FAM:
        nsamp = D[src]["pred"].shape[0]
        for s in range(nsamp):
            cells = []
            P = np.array([D[src]["pred"][s][D[src]["pepca"][k]] for k in COMMON])
            for tgt in FAM:
                Q = np.array([D[tgt]["true"][D[tgt]["pepca"][k]] for k in COMMON])
                R, t = kab(P, Q)
                cells.append(np.sqrt((np.linalg.norm((P @ R.T + t) - Q, axis=1) ** 2).mean()))
            best = FAM[int(np.argmin(cells))]
            print("  %-22s" % f"{src} sample{s}" + "".join(f"{c:14.2f}" for c in cells)
                  + f"   nearest: {best}")



for _seq, _recs in GROUPS.items():
    print("\n" + "#" * 76)
    print(f"# {_seq}   {len(_recs)} records: {' '.join(sorted(_recs))}")
    print("#" * 76)
    analyse(sorted(_recs), _seq)
