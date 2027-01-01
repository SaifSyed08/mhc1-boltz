#!/usr/bin/env python3
"""Does Boltz-2 / OpenDDE-v2 respond to the phosphorylation, and if so, is it right?
Same methodology as scripts/protenix_score.py (deposit, pred_ca, acc_vs_deposit,
pred_vs_pred), just pointed at colabfold-cuda's PDB output instead of Protenix's.
3 seeds per arm stand in for Protenix's 50 samples as the within-arm noise estimate.
"""
import itertools
import json
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, "scripts")
from protenix_score import deposit, pred_ca, acc_vs_deposit, pred_vs_pred  # noqa: E402

ROOT = Path("runs/cfcuda")
sel_all = json.loads(Path("data/chain_selection.json").read_text())
struct_dir = Path("data/processed/structures")

UNMODIFIED = {"7ciq", "7rzd", "7s8f"}
RECORDS = ["7ciq", "7cir", "7cis", "7dyn", "7rzd", "7s8a", "7s8f"]

for engine in ("af3msa", "mol1", "boltz2", "opendde_v2", "protenix2msa"):
    print("\n" + "=" * 80)
    print(f" {engine}")
    print("=" * 80)

    loaded = {}
    for rid in RECORDS:
        for arm in ("mod", "nomod"):
            name = f"{rid}_{arm}"
            seeds = sorted(ROOT.glob(f"{engine}_{name}_seed*_sample0.pdb"))
            if not seeds:
                continue
            try:
                loaded[name] = [pred_ca(p) for p in seeds]
            except ValueError as e:
                print(f"  !! {name}: {e}")

    print(f"\n PEPTIDE RMSD vs deposit  (3 seeds each)")
    print(f" {'job':<10} {'n':>3} {'median':>8} {'best':>8}")
    for name, preds in sorted(loaded.items()):
        rid = name.split("_")[0]
        try:
            dep = deposit(rid, sel_all, struct_dir)
        except Exception as e:
            print(f" {name:<10} !! no deposit: {e}")
            continue
        vals = []
        for pr in preds:
            try:
                v, nf, npep = acc_vs_deposit(pr, dep)
                vals.append(v)
            except ValueError as e:
                print(f"  !! {name}: {e}")
        if vals:
            print(f" {name:<10} {len(vals):>3} {st.median(vals):>8.3f} {min(vals):>8.3f}")

    print(f"\n CHEMICAL RESPONSE: mod vs nomod, against within-arm (seed) spread")
    print(f" {'record':<8} {'within':>8} {'cross':>8} {'ratio':>7}  verdict")
    for rid in RECORDS:
        m, n = loaded.get(f"{rid}_mod"), loaded.get(f"{rid}_nomod")
        if not m or not n:
            continue
        within = []
        for grp in (m, n):
            for x, y in itertools.combinations(range(len(grp)), 2):
                try:
                    within.append(pred_vs_pred(grp[x], grp[y]))
                except ValueError:
                    pass
        cross = []
        for x in m:
            for y in n:
                try:
                    cross.append(pred_vs_pred(x, y))
                except ValueError:
                    pass
        if not within or not cross:
            continue
        w, c = st.median(within), st.median(cross)
        ratio = c / w if w > 0 else float("inf")
        if rid in UNMODIFIED:
            verdict = "YARDSTICK (identical inputs)"
        elif ratio < 1.2:
            verdict = "no chemical response"
        elif ratio < 2.0:
            verdict = "marginal"
        else:
            verdict = "RESPONDS to chemistry"
        print(f" {rid:<8} {w:>8.3f} {c:>8.3f} {ratio:>7.2f}  {verdict}")

    print(f"\n DIRECTION: does the mod arm land closer to its own deposit than nomod does?")
    print(f" {'record':<8} {'mod->dep':>9} {'nomod->dep':>11} {'delta':>8}  reads")
    for rid in RECORDS:
        if rid in UNMODIFIED:
            continue
        m, n = loaded.get(f"{rid}_mod"), loaded.get(f"{rid}_nomod")
        if not m or not n:
            continue
        try:
            dep = deposit(rid, sel_all, struct_dir)
        except Exception:
            continue
        mv = [acc_vs_deposit(pr, dep)[0] for pr in m]
        nv = [acc_vs_deposit(pr, dep)[0] for pr in n]
        dm, dn = st.median(mv), st.median(nv)
        delta = dn - dm  # positive: declaring the mod brought it CLOSER to its own (modified) deposit
        reads = "TOWARD deposit (right direction)" if delta > 0 else "AWAY from deposit (wrong direction)"
        print(f" {rid:<8} {dm:>9.3f} {dn:>11.3f} {delta:>8.3f}  {reads}")
