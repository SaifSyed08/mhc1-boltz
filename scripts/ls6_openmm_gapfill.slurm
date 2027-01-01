#!/bin/bash
#SBATCH -J mhc1-openmm-gapfill
#SBATCH -o logs/openmm_gapfill.%j.out
#SBATCH -e logs/openmm_gapfill.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:30:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

ARM="runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261217"
OUT="runs/eval_val99/openmm_deep_free_7cir_20261217.json"
python3 -I scripts/analysis/openmm_energy_scan.py --arm "$ARM" --id 7cir --n 50 --out "$OUT"
echo "gapfill done rc=$?"
