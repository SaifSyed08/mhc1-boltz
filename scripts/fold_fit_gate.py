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

MEASURED BASELINE, so the threshold is empirical rather than asserted. Boltz-1
pretrained predictions through this exact path -- same load_record, same p+1
residue map, same Kabsch, same 180-CA frame -- score:

    frame fit     0.263 - 0.814 A   (median 0.769)
    n CA matched  180/180 every structure
    TM-score      0.983 - 0.997

and the unmodified 7CIQ arm hits 0.26-0.29 A. Protenix run single-sequence, by
contrast, gave 10.77-24.10 A with 0/480 structures under 10 A. So "a correctly
folded MHC fits under about 2 A" is a measurement on this pipeline, not a
guess, and --validate re-checks it.

RUN --validate FIRST on any new machine or after touching structio/retrieval_
baseline. If Boltz does not score ~0.8 A through this code, the GATE is broken
and every verdict it gives is meaningless -- which is the failure mode that cost
an evening before this script existed.

Usage:
    python3 -I scripts/fold_fit_gate.py --validate               # check the gate itself
    python3 -I scripts/fold_fit_gate.py                          # all protenix arms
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
ap.add_argument("--record", default=None,
                help="force every structure to be scored against this deposit, "
                     "for runs whose filenames carry an arm name rather than a "
                     "record id (the chemistry intervention is all one scaffold)")
ap.add_argument("--validate", action="store_true",
                help="score known-good Boltz output instead, and assert the "
                     "gate itself still works (expect ~0.8 A, demand <2.0)")
args = ap.parse_args()
if args.validate:
    args.root = "runs/chem_intervention_n20/pre"
    args.fail_over = 2.0
    args.record = args.record or "7ciq"   # that experiment's scaffold
root = pathlib.Path(args.root)
print("MHC groove fold accuracy -- 180 alpha1/alpha2 CA, prediction vs deposit")
print("A correctly folded MHC fits under ~2 A. This is the FRAME, not the peptide.\n")
print("%-34s %-6s %7s %7s %7s" % ("model", "fam", "n", "median", "best"))
worst = []
empty = []
dropped = []
if args.validate:
    layout = [(a, "", root / a) for a in sorted(p.name for p in root.iterdir() if p.is_dir())]
else:
    # Two layouts exist and the flat one was silently unsupported, which is
    # why runs/mol1 had never been gated: this expected root/<model>/<family>
    # with the family hard-coded to zhao|epr, so Mol-1's flat epr_msa and
    # zhao_msa directories matched nothing and the gate printed an empty table
    # that reads exactly like "nothing to worry about".
    #
    # Families are now discovered by PREFIX, so an arm suffix (_msa) is kept
    # as part of the family label rather than excluding the arm.
    #
    # The prefixes are IMPORTED from the builder rather than written here. The
    # first version of this fix hard-coded ("zhao", "epr"), which is the same
    # defect one level up: adding cf0/cf1 to the builder left the gate blind to
    # them, and a blind gate prints an empty table that reads like a pass. The
    # builder's FAMILIES dict is the only place a family is declared, so it is
    # the only place the gate should learn their names.
    from protenix_build_inputs import FAMILIES
    FAM_PREFIX = tuple(sorted(FAMILIES))
    # startswith, not ==: runs/protenix also holds inputs_msa/, which the
    # exact-match filter missed, so the drop accounting started reporting four
    # phantom arms built out of input JSONs. An input directory is not an arm.
    subs = sorted(p.name for p in root.iterdir()
                  if p.is_dir() and not p.name.startswith("inputs"))
    flat = [a for a in subs if a.startswith(FAM_PREFIX)]
    if flat:
        layout = [(root.name, a, root / a) for a in flat]
    else:
        layout = [(m, f, root / m / f)
                  for m in subs
                  for f in sorted(
                      q.name for q in (root / m).iterdir()
                      if q.is_dir() and q.name.startswith(FAM_PREFIX))]
    if not layout:
        print("!! no arms discovered under %s -- an empty table is not a "
              "pass. Check the layout." % root)
        raise SystemExit(3)
for model, fam, d in layout:
    if True:
        if not d.is_dir(): continue
        vals = []
        # Three ways a file used to vanish without a trace -- no record in the
        # selection, too few shared groove CA, any exception at all -- with
        # nothing asserting that the number scored equals the number submitted.
        # A partial filename or a changed deposit would then show up only as a
        # quietly smaller n, in a column nobody is told to check. For a script
        # whose whole purpose is removing silent passes that will not do, so
        # every drop is now counted and reported by reason.
        drops = {"no_record": 0, "short_frame": 0, "error": 0}
        errs: dict[str, int] = {}
        # Both suffixes: protenix writes mmCIF, our boltz runs write PDB.
        files = sorted(list(d.rglob("*.cif")) + list(d.rglob("*.pdb")))
        for f in files:
            rid = args.record or f.name.split("_")[0]
            key = rid.upper()
            if key not in sel:
                drops["no_record"] += 1
                continue
            try:
                dep = load_record(rid, sel[key], SD)
                pr = read_ca(f)
                frame = [(p, p + 1) for p in dep["groove_pos"] if p < 180]
                pm, dm = [], []
                for k, (pos0, resnum) in enumerate(frame):
                    if resnum in pr.get("A", {}):
                        pm.append(pr["A"][resnum]); dm.append(dep["groove_ca"][k])
                if len(pm) < 150:
                    drops["short_frame"] += 1
                    continue
                pm, dm = np.array(pm), np.array(dm)
                fit = kabsch_apply(pm, dm, pm)
                vals.append(float(np.sqrt(((fit - dm) ** 2).sum(1).mean())))
            except Exception as e:
                drops["error"] += 1
                k = "%s: %s" % (type(e).__name__, e)
                errs[k] = errs.get(k, 0) + 1
                continue
        if sum(drops.values()):
            dropped.append((model, fam, len(files), dict(drops), errs))
        if vals:
            med = float(np.median(vals))
            flag = "" if med <= 2.0 else ("  <- SUSPECT" if med <= args.fail_over
                                          else "  <- ARM INVALID")
            print("%-34s %-6s %7d %7.2f %7.2f%s" % (model, fam, len(vals), med, min(vals), flag))
            worst.append(med)
        else:
            # An arm that scores nothing used to print nothing, which is the
            # same silent pass the prefix fix removed: runs/mol1/zhao and
            # runs/mol1/epr hold only an ERR file, and the table simply had no
            # row for them. A missing row looks like a family that was never
            # run; it has to be distinguishable from one that ran and failed.
            empty.append((model, fam, len(files)))
            print("%-34s %-6s %7d %7s %7s  <- NO SCORABLE STRUCTURES "
                  "(%d file(s) found)"
                  % (model, fam, 0, "-", "-", len(files)))

    # The gate itself: a non-zero exit so a slurm script can stop rather than
    # go on to produce peptide numbers that cannot mean anything.

if worst and max(worst) > args.fail_over:
    print("\nGATE FAILED: worst median frame fit %.2f A exceeds %.1f A." % (max(worst), args.fail_over))
    print("The groove was not built. Do not score peptides from this arm.")
    raise SystemExit(1)
if dropped:
    print("\nNOT EVERY FILE WAS SCORED. n below is what succeeded, not what was "
          "submitted:")
    for model, fam, nf, dr, errs in dropped:
        print("  %s/%s: %d file(s) found, dropped %s"
              % (model, fam, nf,
                 ", ".join("%d %s" % (v, k) for k, v in dr.items() if v)))
        for k, v in sorted(errs.items(), key=lambda kv: -kv[1])[:3]:
            print("      x%d  %s" % (v, k[:110]))
if empty:
    print("\n%d arm(s) produced no scorable structure: %s."
          % (len(empty), ", ".join("%s/%s" % (m, f) for m, f, _ in empty)))
    print("That is not a pass for those arms -- it is an absence of evidence.")
if worst:
    print("\nGATE PASSED: worst median frame fit %.2f A%s."
          % (max(worst), " (over the arms that scored)" if empty else ""))
