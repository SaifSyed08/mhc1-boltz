#!/bin/bash
#SBATCH -J cfcuda-full
#SBATCH -o /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_full.%j.out
#SBATCH -e /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_full.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:30:00
#SBATCH -A MCB26003

module load cuda/12.8 gcc/13.2.0
cd /work/11751/saifsyed/ls6/mhc1-boltz/third_party/colabfold-cuda
LOCAL_CACHE=/tmp/localfold_cache_$SLURM_JOB_ID
mkdir -p "$LOCAL_CACHE"
echo "copying weights to node-local scratch: $(date)"
cp -r /home1/11751/saifsyed/.cache/localfold/af3am-boltz2 "$LOCAL_CACHE/"
cp -r /home1/11751/saifsyed/.cache/localfold/af3am-opendde_v2 "$LOCAL_CACHE/"
cp -r /home1/11751/saifsyed/.cache/localfold/ccd "$LOCAL_CACHE/"
echo "copy done: $(date)"

OUT=/work/11751/saifsyed/ls6/mhc1-boltz/runs/cfcuda
mkdir -p "$OUT"
rc=0
for model in boltz2 opendde_v2; do
  for job in ../../runs/af3/inputs_cfcuda/zhao/*.json ../../runs/af3/inputs_cfcuda/epr/*.json; do
    name=$(basename "$job" .json)
    out="$OUT/${model}_${name}.pdb"
    echo "### $model $name $(date +%H:%M:%S)"
    ./cf-af3 --job="$job" --model="$model" --accept-model-terms=alphafold3 --weights-dir="$LOCAL_CACHE" --out="$out" || { echo "!! FAILED $model $name"; rc=1; }
  done
done
echo "RUN_EXIT=$rc  end: $(date)"
ls -la "$OUT" | tail -40
