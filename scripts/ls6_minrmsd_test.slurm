#!/bin/bash
#SBATCH -J minrmsd_test
#SBATCH -o logs/minrmsd_test.%j.out
#SBATCH -e logs/minrmsd_test.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:45:00
#SBATCH -A MCB26003

set -uo pipefail
cd "$WORK/mhc1-boltz"
source .venv-ls6/bin/activate
export OMP_NUM_THREADS=4
python3 -I scripts/analysis/openmm_minimized_rmsd_test.py \
  --arm runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216 \
  --id 7cir --n 10 --implicit-solvent --restrain-groove \
  --out runs/eval_val99/minrmsd_restrained_solv_7cir_block16.json
echo "DONE rc=$?"
