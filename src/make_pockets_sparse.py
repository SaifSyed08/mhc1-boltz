"""Sparse pocket conditioning: oracle contacts, but at the size Boltz trains on.

Why this exists
---------------
`src/make_pockets.py` built two pockets and `reports/ls6/RESULT_round6.md` §5
found neither helps, including an oracle pocket of heavy-chain residues within
6 A of the crystal peptide. That oracle is the strong null: perfect contact
information, no effect. But it has one hole, already flagged in
`reports/PLAN_round6.md` §6, and it is the hole a reviewer would push on.

Boltz-1 conditions on a pocket through `pocket_feature`, a per-token 4-way tag
(UNSPECIFIED / UNSELECTED / POCKET / BINDER) concatenated into the **single**
representation `s` (`model/modules/trunk.py:113`), never into the pair
representation `z`. So there is no channel for a true contact map: "peptide
residue 6 touches heavy-chain residue 77" is not expressible. A set of tagged
tokens is the whole vocabulary.

And training tags very few of them. With `train_binder_pocket_conditioned_prop:
0.3` and `binder_pocket_sampling_geometric_p: 0.3`, 30% of samples are pocket
conditioned and `select_subset_from_mask` keeps `geometric(0.3) + 1` tokens,
mean about 4.3, median 3. The oracle run marked 34 to 43. So the null may be a
null about out-of-distribution pocket sizes rather than about contact
information, and the cheapest version of contact conditioning was never tried.

Two pockets, both oracle-grade, both at k = 4 to sit inside the training
distribution:

  sparse4   the 4 heavy-chain residues closest to the peptide by minimum
            heavy-atom distance. Anchor-biased by construction, since the
            tightest contacts are at P2 and the C-terminus.
  central4  the 4 closest heavy-chain residues among those whose nearest
            peptide residue is P4 to P7. That is where the error actually is
            (`RESULT_triage.md` §3: 8 of 12 failures are peptide shape, and §8
            puts the 7ciq/7dyn spread at 6.75 A at P6), so this points the
            conditioning at the central bulge instead of the anchors.

Output: data/pockets_{sparse4,central4}.json, same schema as make_pockets.py,
record id -> {"binder": [peptide asym_id], "pocket": [[hc asym_id, res_idx]]}.

  python src/make_pockets_sparse.py
"""
import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]

K = 4            # matches training's geometric(0.3) + 1 mean of ~4.3
CENTRAL = (4, 7)  # peptide positions, 1-based inclusive


def chain_view(s, name):
    ch = next(c for c in s["chains"] if str(c["name"]) == name)
    res = s["residues"][ch["res_idx"]:ch["res_idx"] + ch["res_num"]]
    return ch, res


def resolved_xyz(atoms, r):
    a = atoms[r["atom_idx"]:r["atom_idx"] + r["atom_num"]]
    return a["coords"][a["is_present"].astype(bool)]


def main():
    sel = json.loads((ROOT / "data" / "chain_selection.json").read_text())
    ids = (ROOT / "data" / "processed" / "validation_ids.txt").read_text().split()
    sparse, central, report = {}, {}, []

    for rid in ids:
        e = sel[rid.upper()]
        s = np.load(ROOT / "data" / "processed" / "structures" / f"{rid}.npz")
        atoms = s["atoms"]
        hc, hres = chain_view(s, e["selected_mhc"])
        pc, pres = chain_view(s, e["selected_peptide"])
        binder = [int(pc["asym_id"])]

        # peptide atoms, kept per residue so a contact can be attributed to a
        # position rather than to the peptide as a whole
        pep = [(i + 1, resolved_xyz(atoms, r)) for i, r in enumerate(pres)]
        pep = [(p, x) for p, x in pep if len(x)]

        # per heavy-chain residue: min distance to the peptide, and which
        # peptide position that minimum belongs to
        rows = []
        for r in hres:
            xyz = resolved_xyz(atoms, r)
            if not len(xyz):
                continue
            best_d, best_p = np.inf, None
            for p, px in pep:
                d = float(np.min(np.linalg.norm(xyz[:, None] - px[None], axis=-1)))
                if d < best_d:
                    best_d, best_p = d, p
            if best_p is not None:
                rows.append((best_d, best_p, int(r["res_idx"])))
        rows.sort()

        def pack(sub):
            return {"binder": binder,
                    "pocket": [[int(hc["asym_id"]), ri] for _, _, ri in sub]}

        sparse[rid] = pack(rows[:K])

        mid = [t for t in rows if CENTRAL[0] <= t[1] <= CENTRAL[1]]
        used_fallback = len(mid) < K
        central[rid] = pack((mid + [t for t in rows if t not in mid])[:K])

        report.append((rid, len(pep), len(rows), round(rows[0][0], 2) if rows else None,
                       [t[1] for t in rows[:K]], len(mid), used_fallback))

    (ROOT / "data" / "pockets_sparse4.json").write_text(json.dumps(sparse))
    (ROOT / "data" / "pockets_central4.json").write_text(json.dumps(central))

    sizes = {rid: len(v["pocket"]) for rid, v in sparse.items()}
    short = [r for r in sizes.items() if r[1] < K]
    fb = [r for r in report if r[6]]
    print(f"{len(report)} records, k = {K}")
    print(f"  sparse4 pocket size: min {min(sizes.values())}, max {max(sizes.values())}")
    print(f"  closest contact distance: median "
          f"{sorted(r[3] for r in report if r[3] is not None)[len(report) // 2]} A")
    import collections
    pos = collections.Counter(p for r in report for p in r[4])
    print(f"  which peptide position owns the tightest contacts: "
          f"{sorted(pos.items())}")
    print(f"  records with fewer than {K} residues contacting P{CENTRAL[0]}-P{CENTRAL[1]} "
          f"(padded from the overall closest): {len(fb)}")
    for r in short:
        print("  check, short pocket:", r)


if __name__ == "__main__":
    main()
