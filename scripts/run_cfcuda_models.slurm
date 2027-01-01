#!/bin/bash
#SBATCH -J cfcuda-run
#SBATCH -o /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_run.%j.out
#SBATCH -e /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_run.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:00:00
#SBATCH -A MCB26003

module load cuda/12.8 gcc/13.2.0
cd /work/11751/saifsyed/ls6/mhc1-boltz/third_party/colabfold-cuda
OUT=/work/11751/saifsyed/ls6/mhc1-boltz/runs/cfcuda
mkdir -p "$OUT"

rc=0
for model in boltz2 opendde_v2; do
  for job in ../../runs/af3/inputs_cfcuda/zhao/*.json ../../runs/af3/inputs_cfcuda/epr/*.json; do
    name=$(basename "$job" .json)
    out="$OUT/${model}_${name}.pdb"
    echo "### $model $name"
    ./cf-af3 --job="$job" --model="$model" --accept-model-terms=alphafold3 --out="$out" || { echo "!! FAILED $model $name"; rc=1; }
  done
done
echo "RUN_EXIT=$rc"
ls -la "$OUT" | tail -40
