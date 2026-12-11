#!/usr/bin/env python3
"""Score the P6 contact-restraint arms: did the restraint reach the pose, and what did it cost?

THE QUESTION ERNEST ASKED. Pin peptide P6 toward its experimentally observed
conformation with contact restraints, then ask three things: can the model be
made to produce the correct structure at all, does it keep it, and is the
confidence of a restrained prediction higher or lower than an unrestrained one.

THE TRAP THIS SCRIPT EXISTS TO AVOID. A strong enough restraint moves atoms
whatever the model believes, so "it reached the pose" is not by itself evidence
of anything. That is why there are three arms and not two:

  p6pin_free   no contacts                 what the model does unaided
  p6pin_real   6 contacts from 7DYN        pins P6 toward the crystal pose
  p6pin_sham   the same 6, each +4 A       pins P6 somewhere it should NOT be

The informative comparison is the 3x2 matrix of (arm) x (which window set it
satisfies), not any single number:

  * free satisfies the REAL windows        -> the model gets there unaided and
                                              the restraint is unnecessary
  * real satisfies REAL, sham satisfies
    SHAM, neither satisfies the other      -> the restraint channel WORKS and is
                                              doing what it is told
  * sham ALSO satisfies REAL               -> the restraint is not localising
                                              anything; windows are too loose
  * real satisfies REAL and sham satisfies
    SHAM equally well                      -> retention measures RESTRAINT
                                              STRENGTH, not anything the model
                                              learned. The release test is void.

NO CRYSTAL FILE IS NEEDED. The restraint windows were derived from 7DYN by
scripts/make_p6_restraints.py and are recorded in the input JSON itself, so
"did it reach the pose" is answered by recomputing those same six interatomic
distances in the prediction and testing them against their own windows. The
crystal mmCIFs live only on the Mac; this runs anywhere the predictions are.

PHOSPHATE GEOMETRY IS CHECKED FIRST, AND THAT ORDERING IS DELIBERATE. Soultana
et al. (bioRxiv 10.64898/2026.11.30.770179, 2026-12-01) found that steering
potentials made phosphate groups MORE distorted. A restrained run can therefore
reach the right POSITION carrying a broken phosphate, and reporting that as
success would be false. If the phosphate is distorted, the position result is
void regardless of how good it looks. Same thresholds as
scripts/geometry_audit.py, restated here so this script's verdict does not
depend on importing another file's constants.

CONFIDENCE COMPARISON, AND THE ONE THING NOT TO DO WITH IT. Compare arms against
each other ONLY. All three arms are single-sequence (USE_MSA=false, because the
Protenix MSA server was returning KeyError 'status' and silently falling back to
one-sequence alignments while still logging use_msa=true). Absolute pLDDT here
is therefore low for reasons that have nothing to do with restraints, and
comparing it against the earlier MSA-enabled runs would be comparing MSA regimes
and calling it a restraint effect.

Chains are matched by SEQUENCE LENGTH, never by chain label, for the same reason
every other script in this project does it: the label depends on the tokenizer.
"""

from __future__ import annotations

import argparse
import collections
import json
import math
import pathlib
import sys

# Phosphate geometry, ideal phosphoserine. Generous on purpose: catching
# distortion, not grading refinement.
P_OG = (1.45, 1.78)      # ester P-O to the side-chain oxygen, ideal ~1.60
P_OT = (1.38, 1.68)      # P to a terminal oxygen, ideal ~1.50
OPO = (98.0, 122.0)      # any O-P-O angle, ideal ~109.5
TERMINAL_O = ("O1P", "O2P", "O3P")


def dist(a, b) -> float:
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b)))


def angle(a, b, c) -> float:
    u = [p - q for p, q in zip(a, b)]
    v = [p - q for p, q in zip(c, b)]
    nu = math.sqrt(sum(x * x for x in u))
    nv = math.sqrt(sum(x * x for x in v))
    if nu == 0.0 or nv == 0.0:
        return float("nan")
    cos = sum(x * y for x, y in zip(u, v)) / (nu * nv)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos))))


def read_cif(path: pathlib.Path):
    """path -> {chain_id: [(seq_id, resname, {atom: (x,y,z)})]} in file order.

    gemmi rather than a hand-rolled parser: Protenix writes mmCIF and the atom
    loop's column ORDER is not guaranteed, so positional parsing is a silent
    corruption waiting to happen.
    """
    import gemmi
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    out: dict[str, list] = {}
    for chain in st[0]:
        residues = []
        for res in chain:
            at = {a.name: (a.pos.x, a.pos.y, a.pos.z) for a in res}
            residues.append((res.seqid.num, res.name, at))
        out[chain.name] = residues
    return out


def pick_chains(chains: dict, want_len: dict) -> dict:
    """Map entity number -> chain id by residue count, not by label.

    want_len maps entity -> expected residue count. Refuses an ambiguous match
    rather than guessing: two chains of the same length would make the mapping
    arbitrary, and an arbitrary mapping produces numbers that look fine.
    """
    got = {}
    for ent, n in want_len.items():
        cands = [cid for cid, res in chains.items() if len(res) == n]
        if len(cands) != 1:
            raise SystemExit(
                f"entity {ent}: expected exactly one chain of {n} residues, "
                f"found {len(cands)} ({cands}). Chain lengths present: "
                f"{ {c: len(r) for c, r in chains.items()} }. Refusing to guess."
            )
        got[ent] = cands[0]
    return got


def phosphate_report(at: dict) -> list[str]:
    """Violations of phosphate internal geometry for one residue's atoms."""
    bad = []
    if "P" not in at:
        return ["no P atom"]
    present = [t for t in TERMINAL_O if t in at]
    if len(present) < 3:
        bad.append(f"only {len(present)}/3 terminal O")
    if "OG" in at:
        d = dist(at["P"], at["OG"])
        if not P_OG[0] <= d <= P_OG[1]:
            bad.append(f"P-OG {d:.3f}")
    else:
        bad.append("no ester OG")
    for t in present:
        d = dist(at["P"], at[t])
        if not P_OT[0] <= d <= P_OT[1]:
            bad.append(f"P-{t} {d:.3f}")
    oxy = (["OG"] if "OG" in at else []) + present
    for i in range(len(oxy)):
        for j in range(i + 1, len(oxy)):
            th = angle(at[oxy[i]], at["P"], at[oxy[j]])
            if th == th and not OPO[0] <= th <= OPO[1]:
                bad.append(f"{oxy[i]}-P-{oxy[j]} {th:.1f}deg")
    return bad


def load_contacts(input_json: pathlib.Path):
    """The restraint windows, read back out of the input that produced the run."""
    d = json.loads(input_json.read_text())
    rec = d[0] if isinstance(d, list) else d
    con = rec.get("constraint", {}) or {}
    contacts = con.get("contact", []) or []
    lens = {}
    for i, s in enumerate(rec.get("sequences", []), start=1):
        key = next(iter(s))
        lens[i] = len(s[key]["sequence"])
    return rec.get("name", input_json.stem), contacts, lens


def measure(cif: pathlib.Path, contacts, lens) -> dict:
    chains = read_cif(cif)
    ent2chain = pick_chains(chains, lens)
    byent = {e: {r[0]: r for r in chains[c]} for e, c in ent2chain.items()}

    res = {"satisfied": 0, "total": 0, "deltas": [], "phos": {}, "missing": []}
    for q in contacts:
        e1, p1, a1 = q["entity1"], q["position1"], q["atom1"]
        e2, p2, a2 = q["entity2"], q["position2"], q["atom2"]
        try:
            at1 = byent[e1][p1][2]
            at2 = byent[e2][p2][2]
        except KeyError:
            res["missing"].append(f"{e1}:{p1} or {e2}:{p2} absent")
            continue
        if a1 not in at1 or a2 not in at2:
            res["missing"].append(f"{a1}@{e1}:{p1} or {a2}@{e2}:{p2} absent")
            continue
        d = dist(at1[a1], at2[a2])
        lo, hi = q["min_distance"], q["max_distance"]
        res["total"] += 1
        if lo <= d <= hi:
            res["satisfied"] += 1
        # Signed distance OUTSIDE the window; 0 when inside.
        res["deltas"].append(0.0 if lo <= d <= hi else (d - hi if d > hi else d - lo))

    # Phosphate geometry on every modified residue of the peptide entity.
    pep_ent = max(lens, key=lambda e: -lens[e]) if lens else None
    pep_ent = min(lens, key=lambda e: lens[e])      # peptide = shortest entity
    for num, name, at in chains[ent2chain[pep_ent]]:
        if name in ("SEP", "TPO", "PTR"):
            v = phosphate_report(at)
            if v:
                res["phos"][f"{name}{num}"] = v
    return res


def confidence(cif: pathlib.Path) -> dict:
    """The summary_confidence json written beside a sample, if present."""
    name = cif.name.replace(".cif", "")
    stem = name.rsplit("_sample_", 1)
    if len(stem) != 2:
        return {}
    cand = cif.parent / f"{stem[0]}_summary_confidence_sample_{stem[1]}.json"
    if not cand.exists():
        return {}
    d = json.loads(cand.read_text())
    return {k: d.get(k) for k in ("plddt", "ptm", "iptm", "ranking_score",
                                  "has_clash", "disorder")}


def mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/protenix/protenix_base_default_v1.0.0")
    ap.add_argument("--inputs", default="runs/protenix/inputs")
    ap.add_argument("--arms", nargs="+",
                    default=["p6pin_free", "p6pin_real", "p6pin_sham"])
    ap.add_argument("--cross", action="store_true",
                    help="also score every arm against EVERY arm's windows. "
                         "This is the matrix that decides whether the restraint "
                         "localises anything, so it is on by default in the "
                         "summary and this flag only adds the per-sample rows.")
    a = ap.parse_args()

    root = pathlib.Path(a.root)
    indir = pathlib.Path(a.inputs)

    windows = {}
    for arm in a.arms:
        j = indir / f"{arm}.json"
        if not j.exists():
            print(f"!! no input json for {arm} at {j}", file=sys.stderr)
            return 1
        windows[arm] = load_contacts(j)

    samples = {}
    for arm in a.arms:
        cifs = sorted((root / arm).rglob("*_sample_*.cif"))
        if not cifs:
            print(f"-- {arm}: no samples yet", file=sys.stderr)
        samples[arm] = cifs

    print("P6 CONTACT-RESTRAINT ARMS")
    print("phosphate geometry is reported FIRST: a distorted phosphate voids "
          "the position result,")
    print("however good it looks. Thresholds: ester P-O "
          f"{P_OG}, terminal P-O {P_OT}, O-P-O {OPO}.")
    print()

    # 1. Phosphate geometry gate.
    print("== phosphate geometry ==")
    gate_ok = True
    for arm in a.arms:
        bad_files = 0
        detail = collections.Counter()
        for cif in samples[arm]:
            _, con, lens = windows[arm]
            r = measure(cif, con, lens)
            if r["phos"]:
                bad_files += 1
                for res, vs in r["phos"].items():
                    for v in vs:
                        detail[f"{res} {v.split()[0]}"] += 1
        flag = "" if bad_files == 0 else "  <-- POSITION RESULT VOID FOR THESE"
        if bad_files:
            gate_ok = False
        print(f"  {arm:14s} {bad_files}/{len(samples[arm])} samples with a "
              f"distorted phosphate{flag}")
        for k, n in detail.most_common(5):
            print(f"       {k} x{n}")
    print(f"  gate: {'PASS' if gate_ok else 'FAIL'}")
    print()

    # 2. The cross matrix: arm vs whose windows.
    print("== restraint satisfaction: rows = arm run, cols = whose windows ==")
    hdr = "  " + " " * 14 + "".join(f"{w.replace('p6pin_',''):>14s}"
                                    for w in a.arms if windows[w][1])
    print(hdr)
    for arm in a.arms:
        row = f"  {arm:14s}"
        for w in a.arms:
            _, con, lens = windows[w]
            if not con:
                continue
            fr = []
            for cif in samples[arm]:
                r = measure(cif, con, lens)
                if r["total"]:
                    fr.append(r["satisfied"] / r["total"])
            row += f"{(mean(fr) if fr else float('nan')):>13.2f} "
        print(row)
    print("  (fraction of that window set's 6 contacts satisfied, mean over samples)")
    print("  free high on REAL -> model needs no restraint.")
    print("  sham high on REAL -> windows too loose to localise anything.")
    print("  real~REAL and sham~SHAM both high -> restraint strength, not learning.")
    print()

    # 3. Confidence, arms against each other only.
    print("== confidence, ARM vs ARM only (all arms single-sequence) ==")
    print(f"  {'arm':14s}{'n':>4s}{'plddt':>9s}{'ptm':>8s}{'iptm':>8s}"
          f"{'ranking':>9s}{'clash':>7s}")
    for arm in a.arms:
        cs = [confidence(c) for c in samples[arm]]
        cs = [c for c in cs if c]
        if not cs:
            print(f"  {arm:14s}{0:>4d}       --")
            continue
        print(f"  {arm:14s}{len(cs):>4d}"
              f"{mean([c['plddt'] for c in cs]):>9.2f}"
              f"{mean([c['ptm'] for c in cs]):>8.3f}"
              f"{mean([c['iptm'] for c in cs]):>8.3f}"
              f"{mean([c['ranking_score'] for c in cs]):>9.3f}"
              f"{mean([c['has_clash'] for c in cs]):>7.2f}")
    print()
    print("  Do NOT compare these against the MSA-enabled runs: these are")
    print("  single-sequence and the difference would be the MSA regime, not")
    print("  the restraint.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
