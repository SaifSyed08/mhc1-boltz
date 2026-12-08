#!/usr/bin/env python3
"""The control that decides whether this project's accuracy axis measures anything.

THE IDEA. Do no modelling at all. For each validation record, find the most
similar peptide of the SAME LENGTH among the TRAINING records, superpose that
training complex's MHC onto this one's, and carry its peptide across unchanged.
Score the result with the same groove-frame peptide CA RMSD everything else here
is scored with.

WHY IT MATTERS MORE THAN ANY MODEL RUN. HLA3DB (Nat Commun 14, 2023,
doi:10.1038/s41467-023-42163-z) characterises the entire class I peptide backbone
landscape as about 35 discrete configurations, largely allotype-independent.
TFold (Structure 32:228-241.e4, 2024) gets its advantage from custom pMHC
templates, and MHC-Fine (Biophys J 123:2902-2909, 2024) calls templates crucial.
If a landscape that discrete can be hit by lookup, then a predictor scoring
0.73 A on this benchmark may be inside a baseline that does no modelling
whatsoever -- and every comparison in reports/ would need restating.

So this script is not a method. It is a floor from above, to sit opposite the
deposited floor from below (reports/RESULT_deposited_floor.md, 0.450 A). The
model is only doing work if it lands between them.

THREE BASELINES, because one number cannot be interpreted alone:

  nearest_peptide   same length, highest peptide sequence identity, groove
                    identity breaking ties. The honest retrieval baseline: it
                    uses only what a predictor is given, the query sequence.
  nearest_groove    same length, highest groove (alpha1/alpha2) identity,
                    peptide identity breaking ties. Says how much of retrieval
                    is "the right allele" rather than "the right peptide".
  oracle_retrieval  same length, the training donor that happens to fit best,
                    chosen WITH knowledge of the answer. Not achievable; it is
                    the ceiling on any retrieval method, so a nearest_peptide
                    score close to it means the selection rule is already good
                    and a large gap means retrieval could be pushed further.

IDENTITY IS NOT LEAKAGE-PROOF ON ITS OWN. A validation record whose peptide is
also in training will retrieve a near-copy and score near zero, which says
nothing about generalisation. So every table is also reported with donors
restricted by maximum peptide identity, and the per-record identity is in the
output. Read the stratified rows, not the headline.

LANDMINES, every one of which has already produced a wrong number in this repo:
  * npz["mask"] marks the valid chains. Several records hold more than one
    complex per asymmetric unit, and ignoring the mask pairs a peptide from one
    copy with an MHC from another -- that produced 54 A and 107 A peptide RMSDs
    once. The chain to use is named in data/chain_selection.json; this script
    takes it from there rather than guessing, and still asserts the mask.
  * atom names in the npz are int8 arrays of 4 holding ASCII MINUS 32, so they
    decode with chr(c+32).
  * residues["res_idx"] is NOT a within-chain offset. Position within the chain
    is the loop index relative to chains["res_idx"].
  * modified residues (SEP/TPO/PTR/E7P/OSE) contribute no CA token through
    Boltz's frame machinery and `atom_center` points at N rather than CA for
    SEP, so CA is selected BY ATOM NAME here. That is the only correct route and
    it matters most on exactly the phospho records.

Run on LS6, from the repo root:
    python3 -I scripts/retrieval_baseline.py
    python3 -I scripts/retrieval_baseline.py --max-donor-identity 0.5
"""

from __future__ import annotations

import argparse
import json
import statistics as st
from pathlib import Path

import numpy as np

GROOVE_LEN = 180   # alpha1 + alpha2, the peptide-binding platform
MIN_GROOVE_CA = 120


# ---------------------------------------------------------------------------
# npz reading
# ---------------------------------------------------------------------------
def decode_name(raw) -> str:
    """Atom name from the int8 quad. The stored values are ASCII MINUS 32."""
    return "".join(chr(int(c) + 32) for c in raw if int(c) != 0).strip()


def chain_ca(d, chain_row) -> tuple[list[int], np.ndarray]:
    """(within-chain residue positions, CA coordinates) for one chain.

    Residue position is the loop index relative to the chain's res_idx, never
    residues["res_idx"], which is a within-entity index and does not mean what
    it looks like.
    """
    res = d["residues"]
    atoms = d["atoms"]
    coords = d["coords"]["coords"]
    start = int(chain_row["res_idx"])
    nres = int(chain_row["res_num"])
    pos, xyz = [], []
    for k in range(nres):
        r = res[start + k]
        if not r["is_present"]:
            continue
        a0, an = int(r["atom_idx"]), int(r["atom_num"])
        ca = None
        for j in range(a0, a0 + an):
            if not atoms[j]["is_present"]:
                continue
            if decode_name(atoms[j]["name"]) == "CA":
                ca = coords[j]
                break
        if ca is None:
            continue   # genuinely no CA; rare, and dropping it is correct
        pos.append(k)
        xyz.append(np.asarray([float(v) for v in ca]))
    return pos, (np.array(xyz) if xyz else np.zeros((0, 3)))


def load_record(rid: str, sel: dict, struct_dir: Path):
    """MHC and peptide CA for one record, using the chains chain_selection names."""
    fp = struct_dir / f"{rid.lower()}.npz"
    if not fp.is_file():
        return None
    d = np.load(fp, allow_pickle=True)
    ch, mask = d["chains"], d["mask"]
    byname = {}
    for i, c in enumerate(ch):
        if not bool(mask[i]):
            continue   # the landmine: invalid ASU copies
        byname[str(c["name"])] = c
    mhc_n, pep_n = sel["selected_mhc"], sel["selected_peptide"]
    if mhc_n not in byname or pep_n not in byname:
        return None
    mpos, mca = chain_ca(d, byname[mhc_n])
    ppos, pca = chain_ca(d, byname[pep_n])
    if len(mca) < MIN_GROOVE_CA or len(pca) == 0:
        return None
    keep = [i for i, p in enumerate(mpos) if p < GROOVE_LEN]
    if len(keep) < MIN_GROOVE_CA:
        return None
    return {"id": rid.lower(),
            "groove_pos": [mpos[i] for i in keep],
            "groove_ca": mca[keep],
            "pep_pos": ppos, "pep_ca": pca,
            "pep_seq": sel["peptide_seq"],
            "groove_seq": sel["mhc_seq"][:GROOVE_LEN]}


# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------
def kabsch(mob: np.ndarray, tgt: np.ndarray):
    mc, tc = mob.mean(0), tgt.mean(0)
    u, _, vt = np.linalg.svd((mob - mc).T @ (tgt - tc))
    rot = vt.T @ np.diag([1.0, 1.0, np.sign(np.linalg.det(vt.T @ u.T))]) @ u.T
    return rot, mc, tc


def transplant_rmsd(donor, query) -> float | None:
    """Carry donor's peptide into query's groove frame, then score it.

    Superposition uses ONLY the groove CA atoms shared by both chains, by
    within-chain position. The peptide is never superposed on anything -- it is
    moved by the groove's transform and measured where it lands, which is the
    same frame src/peptide_rmsd.py uses.
    """
    shared = sorted(set(donor["groove_pos"]) & set(query["groove_pos"]))
    if len(shared) < MIN_GROOVE_CA:
        return None
    di = {p: i for i, p in enumerate(donor["groove_pos"])}
    qi = {p: i for i, p in enumerate(query["groove_pos"])}
    dm = donor["groove_ca"][[di[p] for p in shared]]
    qm = query["groove_ca"][[qi[p] for p in shared]]
    rot, mc, tc = kabsch(dm, qm)

    pshared = sorted(set(donor["pep_pos"]) & set(query["pep_pos"]))
    if not pshared:
        return None
    dpi = {p: i for i, p in enumerate(donor["pep_pos"])}
    qpi = {p: i for i, p in enumerate(query["pep_pos"])}
    dp = donor["pep_ca"][[dpi[p] for p in pshared]]
    qp = query["pep_ca"][[qpi[p] for p in pshared]]
    moved = (dp - mc) @ rot.T + tc
    return float(np.sqrt((np.linalg.norm(moved - qp, axis=1) ** 2).mean()))


def identity(a: str, b: str) -> float:
    """Positional identity over the shorter string. X (modified) never matches.

    Treating X as a wildcard would make a phosphopeptide look identical to its
    unmodified twin, which is the one distinction this project exists to study.
    """
    n = min(len(a), len(b))
    if n == 0:
        return 0.0
    return sum(1 for i in range(n)
               if a[i] == b[i] and a[i] != "X") / n


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain-selection", default="data/chain_selection.json")
    ap.add_argument("--structures", default="data/processed/structures")
    ap.add_argument("--train-ids", default="data/processed/train_ids.txt")
    ap.add_argument("--val-ids", default="data/processed/validation_ids.txt")
    ap.add_argument("--max-donor-identity", type=float, default=None,
                    help="drop donors whose peptide identity to the query "
                         "exceeds this, to measure retrieval without near-copies")
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()

    cs = json.loads(Path(args.chain_selection).read_text())
    sd = Path(args.structures)

    def sel_for(rid):
        return cs.get(rid.upper()) or cs.get(rid.lower())

    def load_set(path):
        out, miss = {}, []
        for line in Path(path).read_text().split():
            rid = line.strip()
            if not rid:
                continue
            s = sel_for(rid)
            if s is None:
                miss.append(rid); continue
            r = load_record(rid, s, sd)
            if r is None:
                miss.append(rid); continue
            out[rid.lower()] = r
        return out, miss

    train, tmiss = load_set(args.train_ids)
    val, vmiss = load_set(args.val_ids)
    print(f"training donors {len(train)} (unusable {len(tmiss)})")
    print(f"validation queries {len(val)} (unusable {len(vmiss)})")
    if vmiss:
        print(f"  unusable validation: {', '.join(sorted(vmiss))}")
    if not val or not train:
        return 1

    # Index donors by peptide length -- CA correspondence is undefined across
    # lengths, and a 9-mer backbone is not a candidate for a 10-mer groove.
    by_len: dict[int, list] = {}
    for r in train.values():
        by_len.setdefault(len(r["pep_seq"]), []).append(r)
    print("donors by peptide length: "
          + ", ".join(f"{L}:{len(v)}" for L, v in sorted(by_len.items())))

    rows = {}
    for rid, q in sorted(val.items()):
        L = len(q["pep_seq"])
        cands = by_len.get(L, [])
        scored = []
        for donor in cands:
            pid = identity(q["pep_seq"], donor["pep_seq"])
            if args.max_donor_identity is not None and pid > args.max_donor_identity:
                continue
            gid = identity(q["groove_seq"], donor["groove_seq"])
            r = transplant_rmsd(donor, q)
            if r is None:
                continue
            scored.append((pid, gid, r, donor["id"]))
        if not scored:
            rows[rid] = {"n_donors": 0, "pep_len": L}
            continue
        np_ = max(scored, key=lambda t: (t[0], t[1]))
        ng = max(scored, key=lambda t: (t[1], t[0]))
        orc = min(scored, key=lambda t: t[2])
        rows[rid] = {
            "pep_len": L, "n_donors": len(scored),
            "nearest_peptide": {"rmsd": np_[2], "donor": np_[3],
                                "pep_id": np_[0], "groove_id": np_[1]},
            "nearest_groove": {"rmsd": ng[2], "donor": ng[3],
                               "pep_id": ng[0], "groove_id": ng[1]},
            "oracle_retrieval": {"rmsd": orc[2], "donor": orc[3],
                                 "pep_id": orc[0], "groove_id": orc[1]},
        }

    usable = {k: v for k, v in rows.items() if v.get("n_donors")}
    print(f"\nscored {len(usable)} of {len(val)} validation records")
    if not usable:
        return 1

    print()
    print("=" * 78)
    tag = ("all donors" if args.max_donor_identity is None
           else f"donors with peptide identity <= {args.max_donor_identity:.2f}")
    print(f" RETRIEVAL BASELINE, groove-frame peptide CA RMSD (A) -- {tag}")
    print(f" {len(usable)} validation records, no modelling of any kind")
    print("=" * 78)
    print(f" {'baseline':<20} {'mean':>8} {'median':>8} {'p90':>8} "
          f"{'under 1 A':>10} {'under 0.5 A':>12}")
    for key in ("nearest_peptide", "nearest_groove", "oracle_retrieval"):
        v = sorted(r[key]["rmsd"] for r in usable.values())
        n = len(v)
        print(f" {key:<20} {st.fmean(v):>8.3f} {st.median(v):>8.3f} "
              f"{v[int(0.9 * (n - 1))]:>8.3f} "
              f"{sum(1 for x in v if x < 1.0):>7}/{n:<3} "
              f"{sum(1 for x in v if x < 0.5):>9}/{n:<3}")

    # Stratify by how close the chosen donor's peptide is. A retrieval score
    # driven by near-identical donors is a leakage measurement, not a baseline.
    print(f"\n nearest_peptide stratified by the chosen donor's peptide identity:")
    strata = [(0.0, 0.4, "under 0.40"), (0.4, 0.6, "0.40-0.60"),
              (0.6, 0.8, "0.60-0.80"), (0.8, 1.0, "0.80-1.00"),
              (1.0, 1.01, "exactly 1.00 (same peptide in training)")]
    for lo, hi, lbl in strata:
        v = [r["nearest_peptide"]["rmsd"] for r in usable.values()
             if lo <= r["nearest_peptide"]["pep_id"] < hi]
        if v:
            print(f"   {lbl:<40} n={len(v):<3} median {st.median(v):.3f}  "
                  f"mean {st.fmean(v):.3f}")

    print(f"\n nearest_peptide by peptide length:")
    for L in sorted({r["pep_len"] for r in usable.values()}):
        v = [r["nearest_peptide"]["rmsd"] for r in usable.values()
             if r["pep_len"] == L]
        print(f"   len {L:<3} n={len(v):<3} median {st.median(v):.3f}  "
              f"mean {st.fmean(v):.3f}")

    for name in ("7ciq", "7cir", "7cis", "7dyn"):
        if name in usable:
            r = usable[name]["nearest_peptide"]
            print(f"\n {name}: nearest_peptide {r['rmsd']:.3f} A from donor "
                  f"{r['donor']} (peptide id {r['pep_id']:.2f}, "
                  f"groove id {r['groove_id']:.2f})")

    print("\n HOW TO READ THIS. Compare the nearest_peptide MEAN against the "
          "model's\n mean on the SAME records, never against a median and never "
          "against a\n different record set (scripts/claim_checks.py). The "
          "deposited floor is\n 0.450 A mean on its 26 records. If retrieval "
          "lands at or below the model,\n the model is not doing work the "
          "benchmark can see.")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps(rows, indent=1))
        print(f"\nwrote {args.json_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
