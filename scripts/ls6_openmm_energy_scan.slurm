#!/bin/bash
#----------------------------------------------------------------------------
# Energy-vs-RMSD correlation test: minimize every sample of 7cir/7dyn's pool
# with OpenMM, see if post-minimization energy tracks RMSD-to-truth. CPU-only
# (OpenMM's LocalEnergyMinimizer needs no GPU), development partition so it
# doesn't spend MCB26003's GPU-hour allocation on a CPU-bound task.
#----------------------------------------------------------------------------

#SBATCH -J mhc1-openmm-scan
#SBATCH -o logs/openmm_scan.%j.out
#SBATCH -e logs/openmm_scan.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

ARM="${SCAN_ARM:-runs/eval_val99/conf_real_20261216}"
N="${SCAN_N:-50}"

for pid in 7cir 7dyn; do
    echo "==== $pid ===="
    python3 -I scripts/analysis/openmm_energy_scan.py --arm "$ARM" --id "$pid" \
        --n "$N" --out "runs/eval_val99/conf_real_20261216/openmm_energy_${pid}.json"
done
echo "done rc=$?"
