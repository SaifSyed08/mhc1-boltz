#!/bin/bash
#SBATCH -J cfcuda-test2
#SBATCH -o /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_test2.%j.out
#SBATCH -e /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_test2.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:15:00
#SBATCH -A MCB26003

module load cuda/12.8 gcc/13.2.0
cd /work/11751/saifsyed/ls6/mhc1-boltz/third_party/colabfold-cuda
LOCAL_CACHE=/tmp/localfold_cache_$SLURM_JOB_ID
mkdir -p "$LOCAL_CACHE"
echo "copying weights to node-local scratch: $(date)"
cp -r /home1/11751/saifsyed/.cache/localfold/af3am-boltz2 "$LOCAL_CACHE/"
cp -r /home1/11751/saifsyed/.cache/localfold/ccd "$LOCAL_CACHE/"
echo "copy done: $(date)"
echo "start: $(date)"
./cf-af3 --job=../../runs/af3/inputs_cfcuda/zhao/7ciq_mod.json --model=boltz2 --accept-model-terms=alphafold3 --weights-dir="$LOCAL_CACHE" --out=/tmp/test_7ciq_mod.pdb
echo "exit=$? end: $(date)"
ls -la /tmp/test_7ciq_mod.pdb* 2>&1
