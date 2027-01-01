#!/bin/bash
#SBATCH -J mhc1-openmm-gapfill2
#SBATCH -o logs/openmm_gapfill2.%j.out
#SBATCH -e logs/openmm_gapfill2.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:30:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

ARM="runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216"
OUT="runs/eval_val99/openmm_deep_free_7dyn_20261216.json"
python3 -I scripts/analysis/openmm_energy_scan.py --arm "$ARM" --id 7dyn --n 50 --out "$OUT"
echo "gapfill2 done rc=$?"
