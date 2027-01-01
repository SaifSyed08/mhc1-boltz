#!/bin/bash
#SBATCH -J mhc1-openmm-deep
#SBATCH -o logs/openmm_deep.%j.out
#SBATCH -e logs/openmm_deep.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

PROTOCOL="${PROTOCOL:?set PROTOCOL=free or restrained}"
RID="${RID:?set RID=7cir or 7dyn}"
BLOCKS="20261216 20261217 20261218 20261219"

for b in $BLOCKS; do
    ARM="runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_${b}"
    OUT="runs/eval_val99/openmm_deep_${PROTOCOL}_${RID}_${b}.json"
    echo "==== $PROTOCOL $RID block $b ===="
    if [ "$PROTOCOL" = "free" ]; then
        python3 -I scripts/analysis/openmm_energy_scan.py --arm "$ARM" --id "$RID" --n 50 --out "$OUT"
    else
        python3 -I scripts/analysis/openmm_restrained_scan.py --arm "$ARM" --id "$RID" --n 50 --k 5000 --out "$OUT"
    fi
done
echo "ALL DONE rc=$?"
