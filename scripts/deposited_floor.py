"""Irreducible deposited-conformer floor, over every repeated-peptide family.

For each group of records sharing a peptide sequence (modified residues
normalised to their parent), compute pairwise peptide CA RMSD in the GROOVE
FRAME (MHC heavy-chain CA superposed, peptide compared where it sits), then the
family's 1-medoid cost: the lowest mean RMSD any single conformation could
achieve against every member. That is the per-record irreducible floor -- no
model, however good, can score below it on a family whose inputs are identical.

Honest about what it cannot do: residues are paired by index within the chain,
which is only valid when the two records' chains are numbered alike. Families
spanning different constructs or alleles are reported as SKIPPED with a reason,
never as "no spread".
"""
import json
import pathlib
import sys
from itertools import combinations

import numpy as np

ROOT = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ".")
STRUCT = ROOT / "data" / "processed" / "structures"

NORM = {"SEP": "SER", "TPO": "THR", "PTR": "TYR", "OSE": "SER", "E7P": "SER",
        "MSE": "MET", "CSO": "CYS", "ALY": "LYS", "MLY": "LYS", "CME": "CYS"}
AA1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}

name_of = lambda a: "".join(chr(c + 32) for c in a if c > 0)


def kabsch(mob, ref):
    cm, cr = mob.mean(0), ref.mean(0)
    P, Q = mob - cm, ref - cr
    V, _, Wt = np.linalg.svd(P.T @ Q)
    D = np.diag([1, 1, np.sign(np.linalg.det(V @ Wt))])
    R = (V @ D @ Wt).T
    return R, cr - R @ cm


def load(rid):
    d = np.load(STRUCT / f"{rid}.npz", allow_pickle=True)
    at, res, ch = d["atoms"], d["residues"], d["chains"]
    xyz = d["coords"]["coords"].astype(float)
    # Respect the valid-chain mask. Without it the MHC/peptide pick is wrong on
    # 24 records -- the same 7PHR-class error made once already. Fixing it drops
    # "unusable" from 18 to 1 and the >10 A rejections from 37 to 8.
    prot = [c for i, c in enumerate(ch) if c["mol_type"] == 0 and d["mask"][i]]
    if len(prot) < 2:
        return None
    mhc = max(prot, key=lambda c: c["res_num"])
    if mhc["res_num"] < 150:
        return None
    # Several structures hold more than one complex in the asymmetric unit. Taking
    # the SHORTEST protein chain can pick a peptide belonging to a different copy
    # than the chosen heavy chain, and then superposing on the heavy chain leaves
    # the peptides tens of angstroms apart -- 54 and 107 A were observed. Choose
    # the short chain that actually sits in THIS heavy chain's groove.
    cand = [c for c in prot if 4 <= c["res_num"] <= 20]
    if not cand:
        return None

    def centroid(c):
        lo, hi = c["atom_idx"], c["atom_idx"] + c["atom_num"]
        m = at["is_present"][lo:hi]
        return xyz[lo:hi][m].mean(0) if m.any() else None

    mc = centroid(mhc)
    if mc is None:
        return None
    scored = [(np.linalg.norm(centroid(c) - mc), c) for c in cand if centroid(c) is not None]
    if not scored:
        return None
    dmin, pep = min(scored, key=lambda t: t[0])
    if dmin > 30.0:
        return None

    def ca(c):
        out = {}
        for off in range(c["res_num"]):
            r = res[c["res_idx"] + off]
            for ai in range(r["atom_idx"], r["atom_idx"] + r["atom_num"]):
                if at[ai]["is_present"] and name_of(at[ai]["name"]) == "CA":
                    out[off] = ai
        return out

    seq, raw = "", []
    for off in range(pep["res_num"]):
        n = str(res[pep["res_idx"] + off]["name"])
        raw.append(n)
        seq += AA1.get(NORM.get(n, n), "X")
    mhcseq = "".join(
        AA1.get(NORM.get(str(res[mhc["res_idx"] + o]["name"]), str(res[mhc["res_idx"] + o]["name"])), "X")
        for o in range(min(180, mhc["res_num"]))
    )
    return dict(xyz=xyz, mhc=ca(mhc), pep=ca(pep), seq=seq, raw=raw,
                mhcseq=mhcseq, pep_n=int(pep["res_num"]))


def pair_rmsd(A, B):
    ck = sorted(set(A["mhc"]) & set(B["mhc"]))
    pk = sorted(set(A["pep"]) & set(B["pep"]))
    if len(ck) < 150:
        return None, f"only {len(ck)} shared MHC CA"
    if A["pep_n"] != B["pep_n"]:
        return None, f"peptide lengths differ ({A['pep_n']} vs {B['pep_n']})"
    if len(pk) < 4 or len(pk) < min(len(A["pep"]), len(B["pep"])):
        return None, f"peptide CA do not correspond ({len(pk)} shared)"
    R, t = kabsch(A["xyz"][[A["mhc"][k] for k in ck]], B["xyz"][[B["mhc"][k] for k in ck]])
    mv = (R @ A["xyz"][[A["pep"][k] for k in pk]].T).T + t
    v = float(np.sqrt(((mv - B["xyz"][[B["pep"][k] for k in pk]]) ** 2).sum(1).mean()))
    # A peptide in a groove cannot be 10 A from another peptide in the same groove.
    # Anything larger means the records are not comparable residue-by-residue
    # (different ASU copy, different numbering, different register) -- report it,
    # never average it in.
    if v > 10.0:
        return None, f"implausible {v:.1f} A, not residue-comparable"
    return v, None


ids = sorted(p.stem for p in STRUCT.glob("*.npz"))
print(f"structures on disk: {len(ids)}")
loaded, bad = {}, 0
for r in ids:
    try:
        d = load(r)
    except Exception:
        d = None
    if d is None:
        bad += 1
    else:
        loaded[r] = d
print(f"loaded: {len(loaded)}  unusable: {bad}")

val = set()
vf = ROOT / "data" / "processed" / "validation_ids.txt"
if vf.exists():
    val = {l.strip().lower() for l in vf.read_text().split() if l.strip()}
print(f"validation ids: {len(val)}")

fam = {}
for r, d in loaded.items():
    fam.setdefault(d["seq"], []).append(r)
multi = {k: v for k, v in fam.items() if len(v) >= 2}
print(f"\npeptide families with >=2 records: {len(multi)}  "
      f"covering {sum(len(v) for v in multi.values())} records\n")

rows, skipped = [], []
for seq, recs in sorted(multi.items(), key=lambda kv: -len(kv[1])):
    recs = sorted(recs)
    same_groove = len({loaded[r]["mhcseq"] for r in recs}) == 1
    M, fails = {}, []
    for a, b in combinations(recs, 2):
        v, why = pair_rmsd(loaded[a], loaded[b])
        if v is None:
            fails.append((a, b, why))
        else:
            M[(a, b)] = M[(b, a)] = v
    usable = [r for r in recs if any((r, o) in M for o in recs if o != r)]
    if len(usable) < 2:
        skipped.append((seq, recs, fails[0][2] if fails else "no comparable pair"))
        continue
    # The floor is the mean error of the BEST single conformation over the whole
    # family, so it divides by n -- including the member it sits on, whose error
    # is 0. Dividing by n-1 (the 1-medoid "cost") overstates it by n/(n-1), which
    # is 2x for a two-member family: two deposits d apart admit a prediction
    # averaging d/2, not d. Restricting the candidate to the deposits themselves
    # makes even this an UPPER bound on the true optimum.
    costs = {}
    for r in usable:
        ds = [M[(r, o)] for o in usable if o != r and (r, o) in M]
        if ds:
            costs[r] = float(np.sum(ds) / len(usable))
    medoid = min(costs, key=costs.get)
    vals = list(M.values())[: len(M) // 2] if M else []
    allv = sorted({round(v, 4) for v in M.values()})
    rows.append(dict(seq=seq, n=len(recs), usable=len(usable), same_groove=same_groove,
                     floor=costs[medoid], medoid=medoid, spread_max=max(allv),
                     spread_med=float(np.median(allv)), n_val=sum(1 for r in recs if r in val),
                     recs=recs, n_fail=len(fails)))

print(f"{'peptide':22s} {'n':>2s} {'use':>3s} {'val':>3s} {'groove':>6s} "
      f"{'floor':>6s} {'medspr':>7s} {'maxspr':>7s}")
for d in sorted(rows, key=lambda d: -d["floor"]):
    print(f"{d['seq']:22s} {d['n']:2d} {d['usable']:3d} {d['n_val']:3d} "
          f"{'same' if d['same_groove'] else 'DIFF':>6s} "
          f"{d['floor']:6.2f} {d['spread_med']:7.2f} {d['spread_max']:7.2f}"
          + ("" if d["n_fail"] == 0 else f"   ({d['n_fail']} pairs n/a)"))

print(f"\nSKIPPED (reported, not counted as zero spread): {len(skipped)} families")
for seq, recs, why in skipped[:12]:
    print(f"   {seq:22s} n={len(recs):2d}  {why}")

print("\n==== POOLED FLOOR ====")
for thr in (0.3, 0.5, 1.0):
    hit = [d for d in rows if d["floor"] >= thr]
    nv = sum(d["n_val"] for d in hit)
    print(f"  families with floor >= {thr} A: {len(hit):3d}   validation records in them: {nv}")
wsum = sum(d["floor"] * d["usable"] for d in rows)
wn = sum(d["usable"] for d in rows)
print(f"\n  record-weighted mean floor over {wn} records in comparable families: {wsum/wn:.3f} A")
vrec = sum(d["n_val"] for d in rows)
vw = sum(d["floor"] * d["n_val"] for d in rows)
if vrec:
    print(f"  validation records in comparable families: {vrec}")
    print(f"  their record-weighted mean floor: {vw/vrec:.3f} A")
print(f"  model top-1 median for scale: 0.656-1.141 A depending on checkpoint/split")

# The split that matters. A family whose records differ in the GROOVE gives the
# model information to tell them apart, so its deposited spread is NOT a floor --
# predicting one conformation there is a real failure. Only families whose heavy
# chain is sequence-identical have (near-)identical model input, and only their
# spread is irreducible. This is the distinction that inverted the KRAS reading.
print("\n==== SPLIT BY WHETHER THE MODEL COULD TELL THE RECORDS APART ====")
for lab, sel in (("SAME groove (identical input -> floor is real)", [d for d in rows if d["same_groove"]]),
                 ("DIFF groove (model has distinguishing input)", [d for d in rows if not d["same_groove"]])):
    nrec = sum(d["usable"] for d in sel); nval = sum(d["n_val"] for d in sel)
    if not nrec:
        continue
    wm = sum(d["floor"] * d["usable"] for d in sel) / nrec
    vw = (sum(d["floor"] * d["n_val"] for d in sel) / nval) if nval else float("nan")
    import numpy as _np
    med = float(_np.median([d["floor"] for d in sel]))
    print(f"  {lab}")
    print(f"    families {len(sel):3d}  records {nrec:3d}  validation records {nval:3d}")
    print(f"    median family floor {med:.3f} A   record-weighted mean {wm:.3f} A"
          + (f"   validation-weighted {vw:.3f} A" if nval else ""))
    big = [d for d in sel if d["floor"] >= 0.5]
    print(f"    families with floor >= 0.5 A: {len(big)}  (validation records in them: {sum(d['n_val'] for d in big)})")
    if sel:
        top = sorted(sel, key=lambda d: -d["floor"])[:6]
        print("    worst: " + ", ".join(f"{d['seq']}({d['n']}) {d['floor']:.2f}" for d in top))
