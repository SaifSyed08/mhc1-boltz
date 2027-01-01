#!/bin/bash
#SBATCH -J cfcuda-build
#SBATCH -o /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_build.%j.out
#SBATCH -e /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_build.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:45:00
#SBATCH -A MCB26003

module load cuda/12.8 gcc/12.2.0
cd /work/11751/saifsyed/ls6/mhc1-boltz/third_party/colabfold-cuda
rm -f cf-af3 cf-af2 cf-ef2
bash build.sh --archs=80
echo "BUILD_EXIT=$?"
ls -la cf-af3 cf-af2 cf-ef2 2>&1
