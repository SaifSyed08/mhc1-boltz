#!/usr/bin/env python3
"""Where does the P4 phosphate END UP, under the v2 restraint arms?

READS OUT job 3672188 (g63_tri_v2 / _sham / _wide, seed 202, n=10 each) and
3672965 (_null) and the matched free arm, which is STATUS.md's next item.

THE QUANTITY IS A POSITION, NOT A DISTANCE. The repo has already paid for this
distinction twice: "satisfying a restrained distance is not getting the
position right" -- 2.14 A of distance bought 0.42 A of position -- and a scorer
that minimised over an atom set reported 2.70 A for a pair 5.045 A apart. So
this script reports, for the SEP at peptide position 4:

    the distance from each predicted phosphorus to the CRYSTAL's phosphorus,
    atom matched BY NAME, in the groove frame,

and separately the peptide CA RMSD, because a restraint can satisfy its demand
by wrecking the pose. It also reports the restrained distances themselves, so
"the channel did something" and "the channel did the right thing" are two
columns rather than one argument.

FRAME: heavy-chain CA with resnum <= 180 (alpha1 + alpha2), shared residues
only, superposed onto the 7DYN deposit. Printed with its n. Never left implicit
-- 180 vs 275 CA differ by up to 0.3 A on these records and that has already
reversed one conclusion in this repo.

THE ARMS (contents verified in runs/protenix/inputs/*.json, not assumed):
  g63_free        no constraint block at all
  g63_tri_v2_null min 0.0   max 30.0   -- a constraint that demands nothing
  g63_tri_v2_wide min 2.0   max 30.0   -- satisfiable by almost any pose
  g63_tri_v2      min 2.2/3.97/3.99  max 3.2/4.97/4.99  -- the crystal's own
                  distances for O3P-Arg62 NH1, O2P-Glu63 OE2, O1P-Glu163 OE1
  g63_tri_v2_sham the same three pairs, every window shifted +4 A
All five carry the SAME three atom pairs, so free-vs-rest isolates PRESENCE and
v2-vs-sham isolates CONTENT at matched tokenization. That is the only contrast
structure in which a difference can be attributed to what the user asked for.

USAGE
  .venv/bin/python -I scripts/score_restraint_v2.py \
      --root ~/work/ls6-pull/protenix_v2 --crystal ~/work/structures/7dyn.cif
  .venv/bin/python -I scripts/score_restraint_v2.py --self-test
"""

from __future__ import annotations

import argparse
import glob
import itertools
import json
import statistics as st
import sys
from pathlib import Path

import numpy as np

PHOS = ("P", "O1P", "O2P", "O3P")
PEP_LEN = 10
FRAME_LEN = 180
# The three restrained pairs, as the input JSONs name them: peptide position 4
# atom -> (heavy-chain residue number, atom name). Crystal values are computed,
# never typed in.
PAIRS = (("O3P", 62, "NH1"), ("O2P", 63, "OE2"), ("O1P", 163, "OE1"))
# THE BASELINE IS `g63_free_s202`, NOT `g63_free`. `g63_free` is SEED 101
# (job 3671190); every other arm here is seed 202. Comparing against it is a
# cross-seed contrast, and that exact error -- in this exact directory -- is
# what fatally retracted RESULT_conditioning_content.md once and what this
# report had to be corrected for on 2026-12-12. The seed is in the output path
# (`.../g63_free/seed_101/predictions/...`), so the directory NAME does not
# carry it and nothing warns you.
ARMS = ("g63_free_s202", "g63_tri_v2_null", "g63_tri_v2_wide",
        "g63_tri_v2", "g63_tri_v2_sham")


def read_atoms_cif(path: Path) -> dict:
    """chain -> resnum -> {'name': resname, atom_name: xyz}.

    Column indices come from the atom_site loop header; mmCIF is
    token-delimited and Protenix, Boltz and the PDB do not agree on column
    order, so assuming positions silently reads the wrong field. One altloc
    only, else a residue's atom is counted twice.
    """
    text = Path(path).read_text().splitlines()
    out: dict = {}
    i = 0
    while i < len(text):
        if text[i].strip() != "loop_":
            i += 1
            continue
        j, cols = i + 1, []
        while j < len(text) and text[j].lstrip().startswith("_"):
            cols.append(text[j].strip())
            j += 1
        if not cols or not cols[0].startswith("_atom_site."):
            i = j
            continue
        idx = {c.split(".", 1)[1]: k for k, c in enumerate(cols)}
        need = ("label_atom_id", "label_comp_id", "Cartn_x", "Cartn_y",
                "Cartn_z")
        for n in need:
            if n not in idx:
                raise ValueError(f"{path}: atom_site loop lacks {n}")
        ck = "auth_asym_id" if "auth_asym_id" in idx else "label_asym_id"
        sk = "auth_seq_id" if "auth_seq_id" in idx else "label_seq_id"
        alt = idx.get("label_alt_id")
        while j < len(text):
            ln = text[j].strip()
            if not ln or ln.startswith(("#", "loop_", "_", "data_")):
                break
            f = ln.split()
            if len(f) < len(cols):
                j += 1
                continue
            if alt is not None and f[alt] not in (".", "?", "A"):
                j += 1
                continue
            try:
                rn = int(f[idx[sk]])
                xyz = np.array([float(f[idx["Cartn_x"]]),
                                float(f[idx["Cartn_y"]]),
                                float(f[idx["Cartn_z"]])])
            except ValueError:
                j += 1
                continue
            ch = f[idx[ck]].strip('"')
            res = out.setdefault(ch, {}).setdefault(rn, {})
            res["name"] = f[idx["label_comp_id"]].strip('"')
            res[f[idx["label_atom_id"]].strip('"')] = xyz
            j += 1
        i = j
    return out


def aa_residues(chain: dict) -> dict:
    """Residues of a chain that are amino acids, by BACKBONE not by name.

    A deposited mmCIF carries waters, glycerol, sulfate and the rest in the
    same chain as the polymer -- 7DYN's chain A holds 635 residues, of which
    276 are protein. Filtering by a blacklist of solvent names is what this
    repo did once and it selected the wrong residue when an unlisted ligand
    appeared. Requiring N, CA and C is a property of the thing itself, and it
    keeps SEP/TPO/PTR, which any amino-acid-name whitelist would drop -- the
    precise records these experiments are about.
    """
    return {n: r for n, r in chain.items()
            if "N" in r and "CA" in r and "C" in r}


def chains_of(st_: dict) -> tuple[str, str]:
    """(heavy chain, peptide chain), counting amino acids only."""
    counts = {c: len(aa_residues(v)) for c, v in st_.items()}
    sizes = sorted(((n, c) for c, n in counts.items()), reverse=True)
    if not sizes or sizes[0][0] == 0:
        raise ValueError(f"no amino-acid chain; counts {counts}")
    mhc = sizes[0][1]
    peps = [c for n, c in sizes if n == PEP_LEN and c != mhc]
    if not peps:
        raise ValueError(f"no chain with exactly {PEP_LEN} amino acids; "
                         f"counts {counts}")
    return mhc, peps[-1]


def kabsch(mob_ref, tgt_ref):
    mc, tc = mob_ref.mean(0), tgt_ref.mean(0)
    h = (mob_ref - mc).T @ (tgt_ref - tc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return lambda x: (x - mc) @ rot.T + tc


def frame_ca(st_: dict, mhc: str) -> dict:
    return {n: r["CA"] for n, r in aa_residues(st_[mhc]).items()
            if n <= FRAME_LEN}


def score_one(pred: dict, xtal: dict, pos: int) -> dict:
    pm, pp = chains_of(pred)
    xm, xp = chains_of(xtal)
    fa, fb = frame_ca(pred, pm), frame_ca(xtal, xm)
    shared = sorted(set(fa) & set(fb))
    if len(shared) < 120:
        raise ValueError(f"only {len(shared)} shared groove CA (need >=120)")
    tf = kabsch(np.array([fa[n] for n in shared]),
                np.array([fb[n] for n in shared]))

    pnums = sorted(aa_residues(pred[pp]))
    xnums = sorted(aa_residues(xtal[xp]))
    if len(pnums) != PEP_LEN or len(xnums) != PEP_LEN:
        raise ValueError(f"peptide lengths {len(pnums)}/{len(xnums)} != {PEP_LEN}")
    pr, xr = pred[pp][pnums[pos - 1]], xtal[xp][xnums[pos - 1]]
    out = {"n_frame": len(shared), "pred_res": pr["name"],
           "xtal_res": xr["name"]}

    # peptide CA RMSD, positional, name-selected CA
    pca = np.array([pred[pp][n]["CA"] for n in pnums])
    xca = np.array([xtal[xp][n]["CA"] for n in xnums])
    d = np.linalg.norm(tf(pca) - xca, axis=1)
    out["pep_ca_rmsd"] = float(np.sqrt((d ** 2).mean()))

    # phosphate atom positions, matched BY NAME
    for a in PHOS:
        if a in pr and a in xr:
            out[f"pos_{a}"] = float(np.linalg.norm(tf(pr[a]) - xr[a]))
        else:
            out[f"pos_{a}"] = float("nan")
    have = [out[f"pos_{a}"] for a in PHOS if np.isfinite(out[f"pos_{a}"])]
    out["pos_phosphate_mean"] = float(np.mean(have)) if have else float("nan")
    out["pos_CA"] = (float(np.linalg.norm(tf(pr["CA"]) - xr["CA"]))
                     if "CA" in pr and "CA" in xr else float("nan"))

    # the restrained distances themselves, in BOTH structures
    for pa, rn, xa in PAIRS:
        key = f"d_{pa}_{rn}{xa}"
        out[key] = (float(np.linalg.norm(pr[pa] - pred[pm][rn][xa]))
                    if pa in pr and rn in pred[pm] and xa in pred[pm][rn]
                    else float("nan"))
        out["x" + key] = (float(np.linalg.norm(xr[pa] - xtal[xm][rn][xa]))
                          if pa in xr and rn in xtal[xm]
                          and xa in xtal[xm][rn] else float("nan"))
    return out


def exact_perm(a: list, b: list) -> float:
    """Two-sided exact permutation p on the difference of means.

    Exact enumeration while the number of splits is small, which it is at
    n=10 vs 10 (184,756). No normal approximation and no bootstrap: the repo
    has an auditor's full enumeration on record for exactly this comparison
    and this reproduces that estimator rather than a near relative of it.
    """
    pool = list(a) + list(b)
    k, obs = len(a), abs(st.mean(a) - st.mean(b))
    total = ge = 0
    for comb in itertools.combinations(range(len(pool)), k):
        s = set(comb)
        x = [pool[i] for i in comb]
        y = [pool[i] for i in range(len(pool)) if i not in s]
        total += 1
        if abs(st.mean(x) - st.mean(y)) >= obs - 1e-12:
            ge += 1
    return ge / total


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path)
    ap.add_argument("--crystal", type=Path,
                    default=Path("~/work/structures/7dyn.cif"))
    ap.add_argument("--pos", type=int, default=4)
    ap.add_argument("--json-out", type=Path)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--all-pairs", action="store_true",
                    help="Holm over every arm pair x both metrics -- the "
                         "family that is honest about post-hoc selection")
    a = ap.parse_args()
    if a.self_test:
        return self_test()
    if not a.root:
        ap.error("--root is required unless --self-test")

    xtal = read_atoms_cif(a.crystal.expanduser())
    xm, xp = chains_of(xtal)
    xnums = sorted(aa_residues(xtal[xp]))
    xr = xtal[xp][xnums[a.pos - 1]]
    print(f"crystal {a.crystal.name}: heavy chain {xm}, peptide {xp}, "
          f"position {a.pos} is {xr['name']}")
    if xr["name"] != "SEP":
        print(f"!! position {a.pos} of the crystal peptide is {xr['name']}, "
              f"not SEP. Phosphate columns will be empty.")
    print("  crystal restrained distances: " + "  ".join(
        f"{pa}-{rn}{xa} "
        f"{np.linalg.norm(xr[pa] - xtal[xm][rn][xa]):.3f}"
        for pa, rn, xa in PAIRS
        if pa in xr and rn in xtal[xm] and xa in xtal[xm][rn]))
    print()

    root = a.root.expanduser()
    res: dict[str, list[dict]] = {}
    failures: list[str] = []
    for arm in ARMS:
        fs = sorted(glob.glob(str(root / arm / "**" / "*.cif"), recursive=True))
        if not fs:
            print(f"-- {arm}: no cif on disk, skipped")
            continue
        rows = []
        for f in fs:
            # DO NOT turn this back into a bare `except: print` and continue.
            # That is STATUS.md's own trap ("never swallow an exception around
            # a scorer"): an arm then scores at n<10 and the table still looks
            # fine. Collect failures and refuse at the end instead.
            try:
                rows.append(score_one(read_atoms_cif(Path(f)), xtal, a.pos))
            except Exception as e:                       # noqa: BLE001
                print(f"!! {arm}/{Path(f).name}: {type(e).__name__}: {e}")
                failures.append(f"{arm}/{Path(f).name}: {e}")
        if rows:
            res[arm] = rows

    if not res:
        print("no arms scored")
        return 1
    # Refuse to pool arms whose coordinates came from different seeds. Protenix
    # writes the seed into the output path, so this is recoverable from the
    # filenames even though the arm directory name hides it.
    import re as _re
    seeds: dict[str, set] = {}
    for arm in res:
        fs = glob.glob(str(root / arm / "**" / "*.cif"), recursive=True)
        seeds[arm] = {m.group(1) for f in fs
                      for m in [_re.search(r"seed[_-]?(\d+)", f)] if m}
    allseeds = set().union(*seeds.values()) if seeds else set()
    print("seeds per arm: " + "  ".join(
        f"{a}={sorted(v) or ['?']}" for a, v in sorted(seeds.items())))
    if len(allseeds) > 1:
        print("!! ARMS SPAN MORE THAN ONE SEED -- these are not comparable.")
        print("!! A cross-seed contrast is what retracted "
              "RESULT_conditioning_content.md; the free arm alone has a "
              "+0.149 A seed effect on record.")
        raise SystemExit("refusing to pool arms from different seeds")

    nf = {r["n_frame"] for rows in res.values() for r in rows}
    print(f"frame: heavy-chain CA resnum <= {FRAME_LEN}, n = "
          f"{sorted(nf)} shared with the deposit")
    pres = {r["pred_res"] for rows in res.values() for r in rows}
    print(f"predicted residue at position {a.pos}: {sorted(pres)}\n")

    cols = ("pos_P", "pos_phosphate_mean", "pos_CA", "pep_ca_rmsd")
    print(f"  {'arm':18s} {'n':>3s} " +
          " ".join(f"{c.replace('pos_',''):>16s}" for c in cols))
    print("  " + "-" * 86)
    for arm in ARMS:
        if arm not in res:
            continue
        rows = res[arm]
        cells = []
        for c in cols:
            v = [r[c] for r in rows if np.isfinite(r[c])]
            cells.append(f"{st.mean(v):7.3f}+-{(st.pstdev(v) if len(v)>1 else 0):.3f}"
                         if v else f"{'n/a':>16s}")
        print(f"  {arm:18s} {len(rows):3d} " + " ".join(f"{c:>16s}" for c in cells))

    print("\n  restrained distances, predicted (crystal value in the header)")
    hdr = "  " + f"{'arm':18s}" + "".join(
        f"{pa}-{rn}{xa} (x={np.linalg.norm(xr[pa]-xtal[xm][rn][xa]):.2f})".rjust(24)
        for pa, rn, xa in PAIRS if pa in xr)
    print(hdr)
    for arm in ARMS:
        if arm not in res:
            continue
        cells = []
        for pa, rn, xa in PAIRS:
            v = [r[f"d_{pa}_{rn}{xa}"] for r in res[arm]
                 if np.isfinite(r[f"d_{pa}_{rn}{xa}"])]
            cells.append((f"{st.mean(v):.3f}+-{st.pstdev(v):.3f}"
                          if len(v) > 1 else "n/a").rjust(24))
        print(f"  {arm:18s}" + "".join(cells))

    if failures:
        print(f"\n!! {len(failures)} structure(s) failed to score:")
        for f in failures:
            print(f"   {f}")
        raise SystemExit("refusing to report means over a partial arm")
    ns = {arm: len(rows) for arm, rows in res.items()}
    if len(set(ns.values())) > 1:
        print(f"\n!! arms have unequal n: {ns}")
        raise SystemExit("refusing to report contrasts over ragged arms")

    print("\n=== contrasts, exact permutation, two-sided ===")
    print("  PRESENCE = free vs null (both untyped demands); "
          "CONTENT = v2 vs sham (same pairs, windows 4 A apart)")
    # The five contrasts were CHOSEN AFTER SEEING THE ARM MEANS, so the honest
    # family is every pair x both metrics, not these five. --all-pairs reports
    # that family; the five are kept because they are what the report argues.
    if a.all_pairs:
        arms = [x for x in ARMS if x in res]
        want = [(x, y, "all-pairs") for i, x in enumerate(arms)
                for y in arms[i + 1:]]
    else:
        want = [("g63_free_s202", "g63_tri_v2_null", "presence+tokenization"),
                ("g63_tri_v2_null", "g63_tri_v2_wide", "a satisfiable floor"),
                ("g63_tri_v2_sham", "g63_tri_v2", "CONTENT (the one that matters)"),
                ("g63_tri_v2_wide", "g63_tri_v2", "content vs a vacuous window"),
                ("g63_free_s202", "g63_tri_v2", "free vs the real restraint")]
    out_rows = []
    for x, y, label in want:
        if x not in res or y not in res:
            continue
        for c in ("pos_P", "pep_ca_rmsd"):
            u = [r[c] for r in res[x] if np.isfinite(r[c])]
            v = [r[c] for r in res[y] if np.isfinite(r[c])]
            if len(u) < 2 or len(v) < 2:
                continue
            p = exact_perm(u, v)
            delta = st.mean(v) - st.mean(u)
            out_rows.append(dict(a=x, b=y, metric=c, delta=delta, p=p,
                                 mean_a=st.mean(u), mean_b=st.mean(v),
                                 n_a=len(u), n_b=len(v), label=label))
            print(f"  {c:14s} {y} - {x}: {delta:+.3f} A  "
                  f"(exact p = {p:.4g}, n={len(u)}/{len(v)})   {label}")
    print(f"\n  {len(out_rows)} tests read "
          f"({'ALL PAIRS x 2 metrics' if a.all_pairs else '5 contrasts x 2 metrics'})"
          f". Holm over them:")
    ps = sorted(((r["p"], r) for r in out_rows), key=lambda t: t[0])
    m = len(ps)
    # Holm REQUIRES a running maximum: the adjusted p-values must be
    # non-decreasing in rank. Without it, tied raw p-values get DECREASING
    # adjusted values and the smaller one is reported too small -- which is
    # how this script once printed 9.7e-05 for one of two contrasts tied at
    # 1.083e-05, purely by list order. Both are 1.083e-04. Found by audit
    # 2026-12-12; the published report inherited the wrong number.
    run = 0.0
    for k, (p, r) in enumerate(ps):
        adj = max(run, min(1.0, p * (m - k)))
        run = adj
        r["p_holm"] = adj
        print(f"    {r['metric']:14s} {r['b']} - {r['a']}: p={p:.4g} "
              f"-> Holm {adj:.4g}" + ("  SURVIVES" if adj < 0.05 else ""))

    if a.json_out:
        a.json_out.write_text(json.dumps(
            dict(crystal=str(a.crystal), pos=a.pos, frame_len=FRAME_LEN,
                 per_arm={k: v for k, v in res.items()},
                 contrasts=out_rows), indent=2, sort_keys=True, default=float))
        print(f"\nwrote {a.json_out}")
    return 0


def self_test() -> int:
    rng = np.random.default_rng(1)
    # a rigid move of a whole complex must score 0 everywhere
    def bb(scale):
        c = rng.normal(size=3) * scale
        return {"N": c + np.array([0.0, 1.2, 0.0]), "CA": c,
                "C": c + np.array([1.5, 0.0, 0.0])}
    mhc = {n: {"name": "ALA", **bb(12)} for n in range(1, 276)}
    pep = {}
    for n in range(1, PEP_LEN + 1):
        pep[n] = {"name": "SER", **bb(1.0)}
    pep[4]["name"] = "SEP"
    for atom in PHOS:
        pep[4][atom] = rng.normal(size=3)
    for rn, atom in ((62, "NH1"), (63, "OE2"), (163, "OE1")):
        mhc[rn][atom] = rng.normal(size=3) * 3
    xtal = {"A": mhc, "C": pep}
    th = 0.41
    rot = np.array([[np.cos(th), -np.sin(th), 0],
                    [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    sh = np.array([3.0, -7.0, 1.5])

    def mv(d):
        return {k: (v @ rot.T + sh if isinstance(v, np.ndarray) else v)
                for k, v in d.items()}
    pred = {"A": {n: mv(r) for n, r in mhc.items()},
            "C": {n: mv(r) for n, r in pep.items()}}
    s = score_one(pred, xtal, 4)
    assert s["n_frame"] == FRAME_LEN, s["n_frame"]
    for k in ("pos_P", "pos_phosphate_mean", "pos_CA", "pep_ca_rmsd"):
        assert abs(s[k]) < 1e-6, (k, s[k])
    # the restrained distance is invariant under the rigid move
    for pa, rn, xa in PAIRS:
        assert abs(s[f"d_{pa}_{rn}{xa}"] - s[f"xd_{pa}_{rn}{xa}"]) < 1e-6
    # a 1 A shift of the phosphorus alone shows up only in pos_P
    pred2 = {"A": pred["A"], "C": {n: dict(r) for n, r in pred["C"].items()}}
    pred2["C"][4]["P"] = pred2["C"][4]["P"] + np.array([1.0, 0, 0])
    s2 = score_one(pred2, xtal, 4)
    assert abs(s2["pos_P"] - 1.0) < 1e-6, s2["pos_P"]
    assert abs(s2["pos_CA"]) < 1e-6
    assert abs(s2["pep_ca_rmsd"]) < 1e-6
    # waters in the peptide chain must not shift the positional index
    wetpep = dict(pred["C"])
    for k in range(12):
        wetpep[900 + k] = {"name": "HOH", "O": rng.normal(size=3)}
    wet = {"A": pred["A"], "C": wetpep}
    s3 = score_one(wet, xtal, 4)
    assert abs(s3["pos_P"]) < 1e-6, s3["pos_P"]
    assert s3["pred_res"] == "SEP", s3["pred_res"]
    # a short peptide is refused, not truncated
    bad = {"A": pred["A"], "C": {n: pred["C"][n] for n in range(1, PEP_LEN)}}
    try:
        score_one(bad, xtal, 4)
    except ValueError:
        pass
    else:
        raise AssertionError("a 9-residue peptide should have been refused")
    # exact permutation: identical samples cannot be significant; separated ones are
    assert exact_perm([1.0] * 5, [1.0] * 5) == 1.0
    p = exact_perm([0.0, 0.1, 0.2, 0.1, 0.0], [5.0, 5.1, 5.2, 5.1, 5.0])
    assert p < 0.01, p
    print(f"  separated-samples exact p = {p:.5f}")
    print("score_restraint_v2 self-test passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
