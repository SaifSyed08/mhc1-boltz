#!/bin/bash
#SBATCH -J minrmsd_truth
#SBATCH -o logs/minrmsd_truth.%j.out
#SBATCH -e logs/minrmsd_truth.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:20:00
#SBATCH -A MCB26003

set -uo pipefail
cd "$WORK/mhc1-boltz"
source .venv-ls6/bin/activate
export OMP_NUM_THREADS=4
python3 -I scripts/analysis/openmm_minimized_rmsd_test.py \
  --arm runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214_keyed_basin_20261216 \
  --id 7cir --sample true --implicit-solvent --restrain-groove
echo "DONE rc=$?"
