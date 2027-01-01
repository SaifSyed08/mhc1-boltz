#!/usr/bin/env python3
"""Pilot: does feeding the clash-clearance-selected best pose back into basin-init,
round after round, help, hurt, or plateau? Simplified proxy selector (largest P6
clash clearance among chemically-intact samples), NOT full k-means clustering --
n per round here (5) is too small for that. Ground truth is known for 7dyn, so real
pep_rmsd is tracked at every round alongside the proxy, specifically to check whether
the proxy is trustworthy to iterate on blindly.
"""
import sys
import json
import argparse
from pathlib import Path

import numpy as np

sys.path.insert(0, "scripts")
sys.path.insert(0, "scripts/analysis")


def extract_seed(src_path, sample_idx, out_path):
    d = np.load(src_path)
    pred = d["pred"]
    if pred.ndim == 2:
        pred = pred[None]
    true = pred[sample_idx]
    resolved = d["resolved"] if "resolved" in d.files else None
    kwargs = {"true": true}
    if resolved is not None:
        kwargs["resolved"] = resolved
    if "record_id" in d.files:
        kwargs["record_id"] = d["record_id"]
    np.savez(out_path, **kwargs)
    print(f"wrote seed {out_path} from sample {sample_idx} of {src_path}, "
          f"true.shape={true.shape}")


def score_round(run_dir, pid, phospho_pos):
    from score_phosbench import Rec
    from openmm_minimize import build_metadata
    import check_chem_validity as ccv

    r = Rec(pid, run_dir)
    good, msg = r.order_ok()
    if not good:
        raise ValueError(f"{pid}: atom order unverified ({msg})")
    n = r.n

    # pep_rmsd from jsonl, matched by record_id, last matching line (same
    # convention used manually earlier tonight).
    pep_rmsd = None
    for rank in (0, 1, 2):
        p = Path(run_dir) / f"val_peptide_rank{rank}.jsonl"
        if not p.exists():
            continue
        last = None
        for line in p.open():
            jr = json.loads(line)
            if jr["record_id"] == pid:
                last = jr
        if last is not None:
            pep_rmsd = np.array(last["pep_rmsd"])
            break
    if pep_rmsd is None:
        raise ValueError(f"no val_peptide_rank*.jsonl line found for {pid} in {run_dir}")
    if len(pep_rmsd) != n:
        raise ValueError(f"pep_rmsd has {len(pep_rmsd)} entries but dump has {n} samples")

    # chem validity per sample, reusing check_chem_validity's own predicate
    chem_ok = np.zeros(n, dtype=bool)
    chem_detail = [None] * n
    for k in range(n):
        try:
            st = ccv.read_dump(pid, run_dir, k)
            v = ccv.violations(st)
            chem_ok[k] = (len(v) == 0)
            chem_detail[k] = v
        except Exception as exc:
            chem_detail[k] = [f"EXC: {type(exc).__name__}: {exc}"]

    # P6 clash clearance, same convention as cluster_clash_generalized.py's run_arm:
    # min over the phosphorylated residue's 4 phosphate atoms of the min distance
    # to any OTHER resolved atom.
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(pid)
    resnum_dump = np.full(r.n_kept, -1, dtype=np.int64)
    resolved_dump = np.zeros(r.n_kept, dtype=bool)
    an_dump = [None] * r.n_kept
    for src_i, dump_i in enumerate(r.remap):
        if dump_i >= 0:
            resnum_dump[dump_i] = atom_res[src_i]
            resolved_dump[dump_i] = r.resolved[dump_i]
            an_dump[dump_i] = r.an[src_i]
    name_to_idx = {}
    for i in range(r.n_kept):
        name_to_idx[(int(resnum_dump[i]), an_dump[i])] = i

    pa = r.peptide_map() if hasattr(r, "peptide_map") else None
    if pa is None:
        import score_state_contrast as S
        pa = S.peptide_map(r)
    sp_ = sorted(pa.keys())
    assert sp_ == list(range(len(sp_))), (pid, sp_)
    PA = np.array([pa[k] for k in sp_])
    p_ca_dumpidx = PA[phospho_pos]
    p_resnum_actual = int(resnum_dump[p_ca_dumpidx])
    sep_atoms = ["P", "O1P", "O2P", "O3P"]
    p_atom_idx = [name_to_idx[(p_resnum_actual, a)] for a in sep_atoms]
    other_mask = (resnum_dump != p_resnum_actual) & resolved_dump
    other_idx = np.where(other_mask)[0]

    clearance = np.zeros(n)
    for k in range(n):
        coords = r.pred[k]
        other_coords = coords[other_idx]
        dmins = [np.linalg.norm(other_coords - coords[ai], axis=1).min() for ai in p_atom_idx]
        clearance[k] = min(dmins)

    print(f"round summary for {run_dir} ({pid}), n={n}")
    for k in range(n):
        print(f"  #{k}: chem_ok={chem_ok[k]!s:5} pep_rmsd={pep_rmsd[k]:.4f} "
              f"clearance={clearance[k]:.4f} "
              f"{'' if chem_ok[k] else ('violations=' + str(chem_detail[k]))}")

    intact_idx = np.where(chem_ok)[0]
    if len(intact_idx) == 0:
        print("NO CHEMICALLY INTACT SAMPLES THIS ROUND -- stopping, do not seed next round")
        summary = {"run_dir": run_dir, "n": n, "n_intact": 0,
                   "pep_rmsd": pep_rmsd.tolist(), "clearance": clearance.tolist(),
                   "chem_ok": chem_ok.tolist(), "selected": None}
        print("JSON: " + json.dumps(summary))
        return summary

    selected = int(intact_idx[np.argmax(clearance[intact_idx])])
    summary = {
        "run_dir": run_dir, "n": n, "n_intact": int(len(intact_idx)),
        "pep_rmsd": pep_rmsd.tolist(), "clearance": clearance.tolist(),
        "chem_ok": chem_ok.tolist(),
        "median_pep_rmsd": float(np.median(pep_rmsd)),
        "best_pep_rmsd": float(pep_rmsd.min()),
        "selected": selected,
        "selected_pep_rmsd": float(pep_rmsd[selected]),
        "selected_clearance": float(clearance[selected]),
        "selected_is_best_rmsd": bool(pep_rmsd[selected] <= pep_rmsd.min() + 1e-9),
        "selected_rmsd_rank": int((pep_rmsd < pep_rmsd[selected]).sum()) + 1,
    }
    print(f"SELECTED sample #{selected}: pep_rmsd={pep_rmsd[selected]:.4f} "
          f"(rank {summary['selected_rmsd_rank']}/{n} by true rmsd), "
          f"clearance={clearance[selected]:.4f}")
    print("JSON: " + json.dumps(summary))
    return summary


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)

    s1 = sub.add_parser("extract-seed")
    s1.add_argument("--src", required=True)
    s1.add_argument("--sample", type=int, required=True)
    s1.add_argument("--out", required=True)

    s2 = sub.add_parser("score-round")
    s2.add_argument("--run-dir", required=True)
    s2.add_argument("--pid", default="7dyn")
    s2.add_argument("--phospho-pos", type=int, default=5)

    a = ap.parse_args()
    if a.cmd == "extract-seed":
        extract_seed(a.src, a.sample, a.out)
    elif a.cmd == "score-round":
        score_round(a.run_dir, a.pid, a.phospho_pos)


if __name__ == "__main__":
    main()
