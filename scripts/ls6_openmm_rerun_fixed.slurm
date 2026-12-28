#!/bin/bash
# ======================================================================
# PROPER RERUN of the two OpenMM analyses whose prior output used
# scrambled beta-2m/peptide coordinates (reports/CORRECTION_openmm_
# position_topology_misalignment.md). CPU-only (development partition,
# no GPU, no MCB26003 GPU-hour cost), so this runs independently of
# whatever is using the GPU queue.
#
# WHAT WAS WRONG, AND WHAT THIS REDOES.
# 1. RESULT_openmm_energy_vs_rmsd.md (2026-12-21): does post-minimization
#    OpenMM energy correlate with peptide RMSD-to-truth on 7cir/7dyn's
#    50-sample conf_real_20261216 pools? Already SENT to Ernest 2026-12-23
#    as "OpenMM energy didn't correlate with structural accuracy" -- that
#    claim is exactly what needs a trustworthy number now.
# 2. openmm_interface_score.py's real-forcefield interface scorer (built
#    for Ernest's own Dec 24 side-chain-resampling + energy-decomposition
#    suggestion): ran twice on 2026-12-24 (jobs 3712082, 3712085) and
#    looked successful (36/36 minimizations converged), but file
#    timestamps on LS6 prove both runs happened on the UNFIXED code --
#    the backup `.orig_before_posbug_fix` is dated Dec 24 18:22, the real
#    fix wasn't written into the live files until Dec 27 15:35, and the
#    interface-score jobs ran Dec 24 19:38-20:31, an hour after the
#    backup and three days before the fix. That output was never written
#    up or sent anywhere, so there is nothing to retract, but there is
#    also no valid prior result to reuse -- this is a first real run, not
#    a second opinion.
#
# Both analyses import the SAME now-fixed build_positions_and_topology()
# (openmm_energy_scan.py), gated below by a marker check before anything
# else runs -- fail loudly rather than silently repeat the Dec 24 mistake.
#
# DIRECTORY DISCIPLINE: every python call below runs with CWD=$REPO, never
# cd'd into scripts/analysis. openmm_interface_score.py's own
# sys.path.insert(0, "scripts") / ("scripts/analysis") and
# openmm_minimize.build_metadata()'s hardcoded "data/processed/structures/
# {id}.npz" are both relative to $REPO -- cd'ing into scripts/analysis
# first (an earlier draft of this script did exactly that) silently
# breaks both path resolutions.
# ======================================================================
#SBATCH -J mhc1-openmm-refix
#SBATCH -o logs/openmm_refix.%j.out
#SBATCH -e logs/openmm_refix.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

echo "OpenMM proper rerun $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

# ---- pre-flight: the fix must actually be in the live files -------------
for f in scripts/analysis/openmm_energy_scan.py scripts/analysis/openmm_minimize.py; do
    grep -q "BUGFIX (2026-12-24)" "$f" \
        || { echo "!! $f does not carry the position/topology fix -- refusing to run"; exit 1; }
done
python3 -I -c "import openmm" 2>/dev/null \
    || { echo "!! OpenMM does not import in this venv"; exit 1; }
echo "== pre-flight: fix markers present in both files, OpenMM imports OK"

# ---- locate the actual modified-residue index on 7cir and 7ciq, rather
# than trust the docstring's "SEP379" against possibly-stale code --------
echo
echo "######## locating the modified residue on 7cir and 7ciq"
python3 -I - <<'PYEOF'
import sys
sys.path.insert(0, "scripts/analysis")
from openmm_minimize import build_metadata

sep_by_id = {}
for rid in ("7cir", "7ciq"):
    d, res, ch, at, elem_src, atom_res, atom_chain, rn = build_metadata(rid)
    mod = sorted(i for i, name in enumerate(rn) if name in ("SEP", "TPO", "PTR"))
    print(f"{rid}: modified residues at index {mod} ({[rn[i] for i in mod]})")
    with open(f"/tmp/sep_resnum_{rid}.txt", "w") as f:
        f.write(str(mod[0]) if mod else "-1")
PYEOF

echo
echo "######## GATE: openmm_interface_score.py --selfcheck on 7cir (has a real SEP)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm runs/eval_val99/conf_real_20261216 --id 7cir --selfcheck
sc_rc=$?
[ "$sc_rc" -eq 0 ] || { echo "!! selfcheck failed (rc=$sc_rc) -- refusing to trust any comparison below"; exit 1; }

# ---- back up any pre-fix output instead of silently overwriting it ------
mkdir -p runs/eval_val99/conf_real_20261216/PREFIX_INVALID
for f in runs/eval_val99/conf_real_20261216/openmm_energy_7cir.json \
         runs/eval_val99/conf_real_20261216/openmm_energy_7dyn.json; do
    [ -f "$f" ] && mv "$f" runs/eval_val99/conf_real_20261216/PREFIX_INVALID/
done
echo "== moved any pre-fix openmm_energy_*.json aside to PREFIX_INVALID/ (not deleted)"

# ---- STEP A: energy-vs-RMSD correlation, same pools, same n, fixed code -
echo
echo "######## STEP A: energy-vs-RMSD rerun (7cir, 7dyn, n=50)"
for pid in 7cir 7dyn; do
    echo "==== $pid ===="
    python3 -I scripts/analysis/openmm_energy_scan.py \
        --arm runs/eval_val99/conf_real_20261216 --id "$pid" --n 50 \
        --out "runs/eval_val99/conf_real_20261216/openmm_energy_${pid}_refixed.json"
done

echo
echo "######## STEP A, continued: join against pep_rmsd and compute Spearman"
python3 -I - <<'PYEOF'
import glob
import json

import numpy as np
from scipy.stats import spearmanr

ARM = "runs/eval_val99/conf_real_20261216"


def load_pep_rmsd(record_id):
    for f in sorted(glob.glob(f"{ARM}/val_peptide_rank*.jsonl")):
        for line in open(f):
            row = json.loads(line)
            if row.get("record_id") == record_id:
                return row["pep_rmsd"]
    raise RuntimeError(f"{record_id}: not found in any val_peptide_rank*.jsonl")


for pid in ("7cir", "7dyn"):
    energy = json.load(open(f"{ARM}/openmm_energy_{pid}_refixed.json"))["results"]
    pep_rmsd = load_pep_rmsd(pid)
    e_after = [r["e_after"] for r in energy]
    idx_all = [i for i in range(len(e_after)) if e_after[i] is not None]
    e_all = [e_after[i] for i in idx_all]
    r_all = [pep_rmsd[i] for i in idx_all]
    rho_all, p_all = spearmanr(e_all, r_all)

    med = float(np.median(e_all))
    mad = float(np.median([abs(x - med) for x in e_all])) or 1.0
    good = [i for i in idx_all if e_after[i] <= 0 and abs(e_after[i] - med) <= 50 * mad]
    if len(good) > 2:
        rho_good, p_good = spearmanr([e_after[i] for i in good], [pep_rmsd[i] for i in good])
    else:
        rho_good, p_good = float("nan"), float("nan")

    print(f"{pid}: n(all)={len(idx_all)} rho_all={rho_all:.3f} p_all={p_all:.3f}  "
          f"n(good)={len(good)} rho_good={rho_good:.3f} p_good={p_good:.3f}  "
          f"flagged={len(idx_all) - len(good)}")
PYEOF

# ---- STEP B: the real paired, same-backbone comparison Ernest asked for -
echo
echo "######## STEP B: 7CIR true (native SEP) vs the SAME backbone dephosphorylated"
echo "---- 7cir true, native (SEP intact):"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm runs/eval_val99/conf_real_20261216 --id 7cir \
    --sample true --n-resample 36 --seed 0 \
    --out runs/eval_val99/conf_real_20261216/ifscore_7cir_true_native_refixed.json

SEP7CIR=$(cat /tmp/sep_resnum_7cir.txt)
echo "---- 7cir true, same backbone, SEP mutated to SER via --dephospho (resnum=$SEP7CIR):"
if [ "$SEP7CIR" -ge 0 ]; then
    python3 -I scripts/analysis/openmm_interface_score.py \
        --arm runs/eval_val99/conf_real_20261216 --id 7cir \
        --sample true --dephospho "$SEP7CIR" --n-resample 36 --seed 0 \
        --out runs/eval_val99/conf_real_20261216/ifscore_7cir_true_dephospho_refixed.json
else
    echo "!! could not resolve a SEP resnum for 7cir -- skipping the dephospho leg"
fi

echo
echo "######## done $(date)"
