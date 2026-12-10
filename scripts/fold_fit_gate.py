"""Did the model build the groove at all? Run this BEFORE scoring any peptide.

The lesson this encodes. The Protenix arm (job 3660583) completed rc=0 with 480
structures, and the first peptide scores were 21-28 A. That reads as a
correspondence bug, and most of an evening went into proving it was not one. The
structures were individually flawless -- consecutive CA-CA 3.77 A, radius of
gyration 18.6 A for a 276-residue domain -- and completely the wrong protein.
Protenix had been run single-sequence, which it was never trained for, and could
not fold MHC-I: median 17 A over the 180 alpha1/alpha2 CA.

No per-structure sanity check catches that. Bond lengths, compactness and clash
counts were all fine. The failure is only visible against a reference, and only
if you look at the FRAME rather than the peptide -- because a peptide RMSD
conflates "the groove is wrong" with "the peptide is in the wrong place in a
correct groove", and those need completely different responses.

So: any new model arm gets this gate first. Under ~2 A, go on and score the
peptide. Over ~5 A, the arm is invalid and the peptide numbers are meaningless
however carefully they are computed.

Usage:
    python3 -I scripts/fold_fit_gate.py                      # all protenix arms
    python3 -I scripts/fold_fit_gate.py --root runs/mol1
"""

import json, pathlib, sys, numpy as np
sys.path.insert(0, "scripts")
from structio import read_ca, kabsch_apply
from retrieval_baseline import load_record
sel = json.loads(pathlib.Path("data/chain_selection.json").read_text())
SD = pathlib.Path("data/processed/structures")
ap = __import__("argparse").ArgumentParser()
ap.add_argument("--root", default="runs/protenix")
ap.add_argument("--fail-over", type=float, default=5.0,
                help="exit 1 if the median fit exceeds this")
args = ap.parse_args()
root = pathlib.Path(args.root)
print("MHC groove fold accuracy -- 180 alpha1/alpha2 CA, prediction vs deposit")
print("A correctly folded MHC fits under ~2 A. This is the FRAME, not the peptide.\n")
print("%-34s %-6s %7s %7s %7s" % ("model", "fam", "n", "median", "best"))
worst = []
for model in sorted(p.name for p in root.iterdir() if p.is_dir() and p.name != "inputs"):
    for fam in ("zhao", "epr"):
        d = root / model / fam
        if not d.is_dir(): continue
        vals = []
        for f in sorted(d.rglob("*.cif")):
            rid = f.name.split("_")[0]
            key = rid.upper()
            if key not in sel: continue
            try:
                dep = load_record(rid, sel[key], SD)
                pr = read_ca(f)
                frame = [(p, p + 1) for p in dep["groove_pos"] if p < 180]
                pm, dm = [], []
                for k, (pos0, resnum) in enumerate(frame):
                    if resnum in pr.get("A", {}):
                        pm.append(pr["A"][resnum]); dm.append(dep["groove_ca"][k])
                if len(pm) < 150: continue
                pm, dm = np.array(pm), np.array(dm)
                fit = kabsch_apply(pm, dm, pm)
                vals.append(float(np.sqrt(((fit - dm) ** 2).sum(1).mean())))
            except Exception:
                continue
        if vals:
            med = float(np.median(vals))
            flag = "" if med <= 2.0 else ("  <- SUSPECT" if med <= args.fail_over
                                          else "  <- ARM INVALID")
            print("%-34s %-6s %7d %7.2f %7.2f%s" % (model, fam, len(vals), med, min(vals), flag))
            worst.append(med)

    # The gate itself: a non-zero exit so a slurm script can stop rather than
    # go on to produce peptide numbers that cannot mean anything.

if worst and max(worst) > args.fail_over:
    print("\nGATE FAILED: worst median frame fit %.2f A exceeds %.1f A." % (max(worst), args.fail_over))
    print("The groove was not built. Do not score peptides from this arm.")
    raise SystemExit(1)
if worst:
    print("\nGATE PASSED: worst median frame fit %.2f A." % max(worst))
