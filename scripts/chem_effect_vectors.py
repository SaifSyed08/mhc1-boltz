"""Chemistry-intervention effects, with the estimand that survived audit.

WHY NOT chem_intervention_analyze.py. That script reports a median of
sample-to-sample distances, and its between-arm table used ONE sample per arm
against a yardstick pooled over 70 pairs -- one draw compared to a median of
seventy. It also justified pairing sample i to sample i as "same seed, so the
sampler noise is common". Both are wrong:

  * writer.py:141 makes the filename suffix the CONFIDENCE RANK, not the
    generation index, so "sample i" is rank i.
  * the initial noise is randn over a shape containing the atom count, which
    differs per arm (3179-3190 here), so the RNG stream diverges and one --seed
    does not give sample i the same draw across separate `boltz predict` calls.

Empirically the pairing bought nothing: diagonal and off-diagonal means of the
5x5 cross matrices agreed to three decimals.

WHAT THIS DOES INSTEAD. Superpose every prediction into one common groove frame,
average each arm's peptide coordinates to get that arm's mean conformation, and
compare arms as vectors. No pairing assumption of any kind. The null scale comes
from each arm's own within-arm scatter (standard error of its mean
conformation), and the p-value from a permutation test over the arm labels,
which assumes only exchangeability under the null.

A scalar RMSD magnitude can coincide for two structurally DIFFERENT responses --
that is how "ASP gives the same number as ALA" slipped through -- so the cosine
between effect vectors is reported alongside, and it is the quantity that caught
it (0.55).

Usage:
    python3 -I scripts/chem_effect_vectors.py --root runs/chem_intervention_n20/pre
"""

from __future__ import annotations

import argparse
import itertools
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from structio import kabsch_apply, read_ca  # noqa: E402

FRAME_MAX_RESNUM = 180
MHC_CH, PEP_CH = "A", "C"
RNG = np.random.default_rng(20261209)


def arm_samples(d: pathlib.Path) -> list[dict]:
    fs = [f for f in sorted(d.rglob("*.pdb")) if "predictions" in str(f)]
    return [read_ca(f) for f in fs]


def common_frame(samples: list[dict], ref: dict) -> np.ndarray:
    """Peptide coords of every sample, moved into the reference's groove frame."""
    rk = sorted(k for k in ref[MHC_CH] if k <= FRAME_MAX_RESNUM)
    pk = sorted(ref[PEP_CH])
    out = []
    for s in samples:
        shared = [k for k in rk if k in s[MHC_CH]]
        fa = np.array([s[MHC_CH][k] for k in shared])
        fb = np.array([ref[MHC_CH][k] for k in shared])
        pep = np.array([s[PEP_CH][k] for k in pk if k in s[PEP_CH]])
        if len(pep) != len(pk):
            raise SystemExit(f"peptide CA mismatch: {len(pep)} vs {len(pk)}")
        out.append(kabsch_apply(fa, fb, pep))
    return np.stack(out)              # (n_samples, n_pep, 3)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/chem_intervention_n20/pre")
    ap.add_argument("--base", default="none")
    ap.add_argument("--perm", type=int, default=20000)
    a = ap.parse_args()
    root = pathlib.Path(a.root)

    arms = sorted(p.name for p in root.iterdir() if p.is_dir())
    raw = {}
    for arm in arms:
        s = arm_samples(root / arm)
        if s:
            raw[arm] = s
    if a.base not in raw:
        raise SystemExit(f"no {a.base} arm under {root}")

    ref = raw[a.base][0]
    coords = {arm: common_frame(s, ref) for arm, s in raw.items()}
    print(f"root {root}")
    print("samples per arm: " + ", ".join(f"{k}={len(v)}" for k, v in coords.items()))

    # mean conformation and its standard error, per arm
    mean = {k: v.mean(0) for k, v in coords.items()}
    sem = {}
    for k, v in coords.items():
        n = len(v)
        # se of the mean position, pooled over atoms -> one scalar scale
        sem[k] = float(np.sqrt((v.var(0, ddof=1) / n).sum()))

    base = mean[a.base]
    print(f"\nARM EFFECT vs '{a.base}' -- norm of the mean conformational shift")
    print(f"{'arm':<12}{'n':>4}{'effect':>9}{'se':>8}{'effect/se':>11}")
    for k in sorted(coords, key=lambda x: np.linalg.norm(mean[x] - base)):
        if k == a.base:
            continue
        eff = float(np.linalg.norm(mean[k] - base))
        sc = float(np.sqrt(sem[k] ** 2 + sem[a.base] ** 2))
        print(f"{k:<12}{len(coords[k]):>4}{eff:>9.3f}{sc:>8.3f}{eff / sc:>11.1f}x")

    def perm_p(x: np.ndarray, y: np.ndarray) -> float:
        """Exchangeability test on the distance between arm-mean effects."""
        ex, ey = x.mean(0) - base, y.mean(0) - base
        obs = np.linalg.norm(ex - ey)
        pool = np.concatenate([x, y])
        nx = len(x)
        hits = 0
        for _ in range(a.perm):
            idx = RNG.permutation(len(pool))
            px = pool[idx[:nx]].mean(0) - base
            py = pool[idx[nx:]].mean(0) - base
            if np.linalg.norm(px - py) >= obs:
                hits += 1
        return (hits + 1) / (a.perm + 1)

    print(f"\nCONTRASTS -- magnitude, direction, and a {a.perm}-permutation p")
    print(f"{'contrast':<26}{'|d|':>8}{'null':>8}{'ratio':>8}{'p':>9}{'cos':>7}")
    pairs = [(x, y) for x, y in itertools.combinations(sorted(coords), 2)
             if a.base not in (x, y)]
    rows = []
    for x, y in pairs:
        ex, ey = mean[x] - base, mean[y] - base
        d = float(np.linalg.norm(ex - ey))
        sc = float(np.sqrt(sem[x] ** 2 + sem[y] ** 2))
        cos = float((ex * ey).sum() / (np.linalg.norm(ex) * np.linalg.norm(ey)))
        rows.append((d / sc, x, y, d, sc, perm_p(coords[x], coords[y]), cos))
    for ratio, x, y, d, sc, p, cos in sorted(rows, reverse=True):
        star = "  <-" if p < 0.05 else ""
        print(f"{x+' vs '+y:<26}{d:>8.3f}{sc:>8.3f}{ratio:>7.1f}x{p:>9.4f}{cos:>7.3f}{star}")

    # the question the arity controls exist to answer
    print("\nARITY: is a double substitution's response explained by being double?")
    for ph, al in (("sep4_sep6", "ala4_ala6"), ("asp4_asp6", "ala4_ala6")):
        if ph in coords and al in coords:
            ep, ea = mean[ph] - base, mean[al] - base
            np_, na = np.linalg.norm(ep), np.linalg.norm(ea)
            d = float(np.linalg.norm(ep - ea))
            sc = float(np.sqrt(sem[ph] ** 2 + sem[al] ** 2))
            cos = float((ep * ea).sum() / (np_ * na))
            print(f"  {ph} {np_:.3f} vs {al} {na:.3f} -> |d| {d:.3f} "
                  f"({d/sc:.1f}x, p={perm_p(coords[ph], coords[al]):.4f}, cos {cos:.3f})")
    print("\n  Read: if the phospho double and the alanine double are "
          "indistinguishable,\n  the double-phosphate response was arity, not "
          "chemistry.")


if __name__ == "__main__":
    main()
