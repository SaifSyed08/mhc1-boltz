#!/usr/bin/env python3
"""Score the Protenix cross-model arm, in the same frame as everything else.

TWO QUANTITIES, and the second is the one that matters.

1. ACCURACY against the deposit, so Protenix sits on the same axis as our Boltz
   numbers. Superposition is on the 180 alpha1/alpha2 CA, via
   scripts/structio.py, because a 275-CA frame gives different answers and that
   difference has already produced one wrong conclusion in this repo.

2. CHEMICAL RESPONSE: the distance between the `mod` and `nomod` predictions of
   the SAME record, against the within-arm sampling spread. This needs no
   deposit and no floor argument, which is exactly why it is the strong one. Our
   claim about Boltz is that this distance is indistinguishable from sampling
   noise. If Protenix behaves the same way, the finding is a property of the
   whole AF3-style family and that is a bigger paper than a Boltz bug. If
   Protenix separates them, the finding is specific to Boltz and the interesting
   question becomes what Protenix does differently.

   For the records that carry no modification at all (7CIQ, 7RZD, 7S8F) the two
   arms are IDENTICAL inputs, so their mod-vs-nomod distance is pure sampler
   noise. Those records are the built-in yardstick and are reported as such.

A NOTE ON RESIDUE NUMBERING. Deposit groove positions come out of the npz as
0-based loop offsets; predicted mmCIF residues are 1-based. The mapping is
pos+1, applied explicitly below rather than left to coincidence.
"""

from __future__ import annotations

import argparse
import itertools
import json
import statistics as st
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from structio import GROOVE_180, kabsch_apply, read_ca  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

MHC_CH, PEP_CH = "A", "C"
MIN_FRAME_CA = 50


def deposit(rid: str, sel_all: dict, struct_dir: Path):
    """Deposit groove and peptide CA, reusing the retrieval baseline's loader."""
    from retrieval_baseline import load_record
    return load_record(rid, sel_all[rid.upper()], struct_dir)


def pred_ca(path: Path):
    d = read_ca(path)
    if MHC_CH not in d or PEP_CH not in d:
        raise ValueError(f"{path.name}: chains {sorted(d)} -- expected "
                         f"{MHC_CH} (MHC) and {PEP_CH} (peptide). Input JSON "
                         f"chain order may be wrong.")
    return d


def acc_vs_deposit(pred: dict, dep: dict) -> tuple[float, int, int]:
    """Peptide CA RMSD of a prediction against its deposit, 180-CA frame."""
    frame = [(p, p + 1) for p in dep["groove_pos"] if p < GROOVE_180]
    pm, dm = [], []
    for k, (pos0, resnum) in enumerate(frame):
        if resnum in pred[MHC_CH]:
            pm.append(pred[MHC_CH][resnum])
            dm.append(dep["groove_ca"][k])
    if len(pm) < MIN_FRAME_CA:
        raise ValueError(f"only {len(pm)} shared groove CA")
    pep_pos = list(dep["pep_pos"])
    pp, dp = [], []
    for k, pos0 in enumerate(pep_pos):
        if pos0 + 1 in pred[PEP_CH]:
            pp.append(pred[PEP_CH][pos0 + 1])
            dp.append(dep["pep_ca"][k])
    if not pp:
        raise ValueError("no shared peptide CA")
    moved = kabsch_apply(np.array(pm), np.array(dm), np.array(pp))
    d = np.linalg.norm(moved - np.array(dp), axis=1)
    return float(np.sqrt((d ** 2).mean())), len(pm), len(pp)


def pred_vs_pred(a: dict, b: dict) -> float:
    """Peptide RMSD between two predictions, 180-CA frame."""
    frame = sorted(r for r in (set(a[MHC_CH]) & set(b[MHC_CH]))
                   if r <= GROOVE_180)
    pep = sorted(set(a[PEP_CH]) & set(b[PEP_CH]))
    if len(frame) < MIN_FRAME_CA or not pep:
        raise ValueError(f"{len(frame)} frame CA, {len(pep)} peptide CA")
    am = np.array([a[MHC_CH][r] for r in frame])
    bm = np.array([b[MHC_CH][r] for r in frame])
    ap = np.array([a[PEP_CH][r] for r in pep])
    bp = np.array([b[PEP_CH][r] for r in pep])
    d = np.linalg.norm(kabsch_apply(am, bm, ap) - bp, axis=1)
    return float(np.sqrt((d ** 2).mean()))


def collect(root: Path, sample_dirs_only: bool = False) -> dict[str, dict[str, list[Path]]]:
    """model -> job name -> sorted sample structures.

    sample_dirs_only is for ALPHAFOLD 3, whose output tree is

        <job>/<job>_model.cif                       <- the RANKED BEST, a duplicate
        <job>/seed-N_sample-M/<job>_seed-N_sample-M_model.cif

    The top-level file repeats whichever sample ranked first, so counting it would give
    that one sample double weight -- deflating the within-arm spread and perturbing the
    mod-vs-nomod distance by an amount that differs per arm, i.e. exactly the statistic
    this script exists to compare. The flag defaults to False so Protenix numbers already
    published from this script are reproduced bit-identically.
    """
    out: dict[str, dict[str, list[Path]]] = {}
    for model_dir in sorted(p for p in root.iterdir() if p.is_dir()
                            and p.name != "inputs"):
        jobs: dict[str, list[Path]] = {}
        for f in sorted(model_dir.rglob("*.cif")):
            if sample_dirs_only and not f.parent.name.startswith("seed-"):
                continue
            # job name is the directory Protenix names after the input job
            name = None
            for part in f.parts:
                if part.endswith(("_mod", "_nomod")):
                    name = part
                    break
            if name is None:
                continue
            jobs.setdefault(name, []).append(f)
        if jobs:
            out[model_dir.name] = jobs
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="runs/protenix")
    ap.add_argument("--structures", default="data/processed/structures")
    ap.add_argument("--selection", default="data/chain_selection.json")
    ap.add_argument("--sample-dirs-only", action="store_true",
                    help="AlphaFold 3 layout: count only cif inside seed-*_sample-* dirs, "
                         "skipping the top-level ranked-best duplicate")
    a = ap.parse_args()

    root = Path(a.root)
    if not root.is_dir():
        print(f"!! no {root}; run scripts/ls6_protenix.slurm first")
        return 1
    sel_all = json.loads(Path(a.selection).read_text())
    struct_dir = Path(a.structures)
    found = collect(root, sample_dirs_only=a.sample_dirs_only)
    if not found:
        print(f"!! no predictions under {root}")
        return 1

    for model, jobs in found.items():
        print("\n" + "=" * 80)
        print(f" {model}   (superposed on {GROOVE_180} alpha1/alpha2 CA)")
        print("=" * 80)

        loaded = {}
        for name, paths in sorted(jobs.items()):
            try:
                loaded[name] = [pred_ca(p) for p in paths]
            except ValueError as e:
                print(f"  !! {name}: {e}")

        # --- 1. accuracy against the deposit ----------------------------
        # "ACCURACY vs deposit" used to head this block, which reads as though it
        # reports how good the structure is. It reports PEPTIDE RMSD, and a
        # peptide RMSD conflates "the groove is wrong" with "the peptide sits
        # wrongly in a correct groove". Those need opposite responses, and for
        # job 3660583 the answer was the first while the number looked like the
        # second. Run scripts/fold_fit_gate.py before trusting anything here.
        print(f"\n PEPTIDE RMSD vs deposit  (run fold_fit_gate.py first:")
        print(f"   a wrong groove makes every number below meaningless)")
        print(f" {'job':<16} {'n':>3} {'median':>8} {'best':>8}  frame/pep CA")
        for name, preds in sorted(loaded.items()):
            rid = name.split("_")[0]
            dep = deposit(rid, sel_all, struct_dir)
            if dep is None:
                print(f" {name:<16} (no deposit loaded)")
                continue
            vals, nf, npep = [], 0, 0
            for pr in preds:
                try:
                    v, nf, npep = acc_vs_deposit(pr, dep)
                    vals.append(v)
                except ValueError as e:
                    print(f"  !! {name}: {e}")
            if vals:
                print(f" {name:<16} {len(vals):>3} {st.median(vals):>8.3f} "
                      f"{min(vals):>8.3f}  {nf}/{npep}")

        # --- 2. chemical response against sampling noise ----------------
        print(f"\n CHEMICAL RESPONSE: mod vs nomod, against within-arm spread")
        print(f" {'record':<8} {'within-arm':>11} {'mod-vs-nomod':>13} "
              f"{'ratio':>7}  verdict")
        recs = sorted({n.rsplit("_", 1)[0] for n in loaded})
        UNMODIFIED = {"7ciq", "7rzd", "7s8f"}
        for rid in recs:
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
            print(f" {rid:<8} {w:>11.3f} {c:>13.3f} {ratio:>7.2f}  {verdict}")

    print("\n HOW TO READ. The yardstick rows carry no modification in either"
          "\n arm, so their mod-vs-nomod distance is pure sampler noise and the"
          "\n ratio should sit near 1.0. A modified record whose ratio also sits"
          "\n near 1.0 is ignoring the chemistry the same way Boltz does. Compare"
          "\n the matched-cutoff model against the 2025 model before concluding"
          "\n anything: a difference between them is memorisation, not chemistry.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
