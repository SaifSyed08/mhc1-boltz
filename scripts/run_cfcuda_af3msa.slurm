#!/bin/bash
#SBATCH -J cfcuda-af3msa
#SBATCH -o /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_af3msa.%j.out
#SBATCH -e /work/11751/saifsyed/ls6/mhc1-boltz/logs/cfcuda_af3msa.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:30:00
#SBATCH -A MCB26003

module load cuda/12.8 gcc/13.2.0
cd /work/11751/saifsyed/ls6/mhc1-boltz/third_party/colabfold-cuda
LOCAL_CACHE=/tmp/localfold_cache_$SLURM_JOB_ID
mkdir -p "$LOCAL_CACHE"
cp -r /home1/11751/saifsyed/.cache/localfold/af3am-* "$LOCAL_CACHE/" 2>/dev/null
./cpp/featurise/fetch-weights --weights-dir="$LOCAL_CACHE" --accept-model-terms=alphafold3 af3 2>&1
cp -r /home1/11751/saifsyed/.cache/localfold/ccd "$LOCAL_CACHE/" 2>/dev/null

OUT=/work/11751/saifsyed/ls6/mhc1-boltz/runs/cfcuda
mkdir -p "$OUT"
rc=0
model=af3
for job in ../../runs/af3/inputs_cfcuda_msa/*/*.json; do
  name=$(basename "$job" .json)
  out="$OUT/${model}msa_${name}.pdb"
  echo "### $model $name $(date +%H:%M:%S)"
  ./cf-af3 --job="$job" --model="$model" --accept-model-terms=alphafold3 --weights-dir="$LOCAL_CACHE" --out="$out" || { echo "!! FAILED $model $name"; rc=1; }
done
echo "RUN_EXIT=$rc  end: $(date)"
ls "$OUT" | grep -E '^af3msa_' | grep -v seed | wc -l
