"""How big are the pocket-conditioning effects, not just how often do they help?

`round6_pockets.py` reports a paired median and a sign test per arm, which
answers "does conditioning help" and stops there. It cannot distinguish "nothing
moves" from "half improve a lot and half worsen a lot", and a null median is
consistent with both. This reports the magnitude distribution so the difference
is visible.

It also separates the paired MEAN from the paired MEDIAN, because a single record
can carry a mean and did: 7wj3's rescue is most of the oracle arm's mean shift.

Baseline is `eval_val99/pretrained`, paired per record. Note `plain` is NOT a
pocket-free control -- `val_binder_pocket_conditioned_prop: 0.3` means roughly
30% of ligand-bearing records get a two-token pocket even there -- so the
pretrained baseline is the honest comparator and `plain` is reported as an arm.

Usage:
    python scripts/pocket_magnitude.py                    # default root
    python scripts/pocket_magnitude.py --root ~/work/ls6-pull
"""
import argparse
import glob
import json
import pathlib
import statistics as S
from math import comb

ARMS = ["plain", "pseudoseq", "oracle", "sparse4", "central4"]


def load(pattern):
    """record_id -> row, from every jsonl matching pattern. Sanity rows dropped."""
    out = {}
    for path in sorted(glob.glob(pattern)):
        with open(path) as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                row = json.loads(line)
                if row.get("sanity"):
                    continue
                rid = row.get("record_id")
                if rid is None or row.get("pep_rmsd_mean") is None:
                    continue
                out[rid] = row
    return out


def sign_p(k, n):
    """Two-sided sign test, exact. k successes of n, p = 0.5."""
    if n == 0:
        return 1.0
    obs = comb(n, k)
    return min(1.0, sum(comb(n, i) for i in range(n + 1) if comb(n, i) <= obs) / 2 ** n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(pathlib.Path.home() / "work" / "ls6-pull"),
                    help="directory holding eval_pocket/ and eval_val99/")
    ap.add_argument("--thresh", type=float, default=0.5,
                    help="magnitude threshold in Angstrom (default 0.5)")
    args = ap.parse_args()
    root = pathlib.Path(args.root).expanduser()

    base = load(str(root / "eval_val99" / "pretrained" / "*.jsonl"))
    if not base:
        raise SystemExit(f"ERROR: no baseline rows under {root}/eval_val99/pretrained")
    print(f"baseline eval_val99/pretrained: {len(base)} records\n")

    print(f"{'arm':10s} {'n':>3s} {'pairedMed':>10s} {'pairedMean':>11s} "
          f"{'improved':>9s} {'p':>6s} {'|d|>'+str(args.thresh):>7s} "
          f"{'|d|<0.1':>8s}")
    summaries = {}
    for arm in ARMS:
        rows = load(str(root / "eval_pocket" / arm / "*.jsonl"))
        ids = sorted(set(rows) & set(base))
        if not ids:
            print(f"{arm:10s} no overlapping rows")
            continue
        diff = {i: rows[i]["pep_rmsd_mean"] - base[i]["pep_rmsd_mean"] for i in ids}
        d = list(diff.values())
        imp = sum(x < 0 for x in d)
        big = sum(abs(x) > args.thresh for x in d)
        tiny = sum(abs(x) < 0.1 for x in d)
        print(f"{arm:10s} {len(ids):3d} {S.median(d):+10.3f} {S.mean(d):+11.3f} "
              f"{imp:4d}/{len(ids):<4d} {sign_p(imp, len(ids)):6.3f} "
              f"{big:7d} {tiny:8d}")
        summaries[arm] = diff

    for arm, diff in summaries.items():
        d = list(diff.values())
        print(f"\n--- {arm}: magnitude distribution ---")
        for lo, hi in ((0, .1), (.1, .25), (.25, .5), (.5, 1), (1, 1e9)):
            n = sum(1 for x in d if lo <= abs(x) < hi)
            label = f">{lo}" if hi > 1e8 else f"{lo}-{hi}"
            print(f"  |delta| {label:9s} {n:3d}")
        moved = sorted(diff.items(), key=lambda kv: -abs(kv[1]))[:6]
        print(f"  largest movers (negative = pocket helps):")
        for rid, dv in moved:
            print(f"    {rid:8s} {dv:+8.3f}   "
                  f"({base[rid]['pep_rmsd_mean']:.2f} -> "
                  f"{base[rid]['pep_rmsd_mean'] + dv:.2f})")
        # Does one record carry the mean?
        if len(d) > 1:
            worst = max(diff.items(), key=lambda kv: abs(kv[1]))
            without = [v for k, v in diff.items() if k != worst[0]]
            print(f"  mean {S.mean(d):+.3f}, median {S.median(d):+.3f}; "
                  f"dropping {worst[0]} gives mean {S.mean(without):+.3f}")


if __name__ == "__main__":
    main()
