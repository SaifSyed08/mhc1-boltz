#!/bin/bash
#SBATCH -J cfcuda-test1
#SBATCH -o /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_test1.%j.out
#SBATCH -e /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_test1.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:15:00
#SBATCH -A MCB26003

module load cuda/12.8 gcc/13.2.0
cd /work/11751/saifsyed/ls6/mhc1-boltz/third_party/colabfold-cuda
echo "start: $(date)"
./cf-af3 --job=../../runs/af3/inputs_cfcuda/zhao/7ciq_mod.json --model=boltz2 --accept-model-terms=alphafold3 --out=/tmp/test_7ciq_mod.pdb
echo "exit=$? end: $(date)"
ls -la /tmp/test_7ciq_mod.pdb* 2>&1
