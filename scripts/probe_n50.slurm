#!/bin/bash
#SBATCH -J mhc1-nprobe50
#SBATCH -o logs/nprobe50.%j.out
#SBATCH -e logs/nprobe50.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:45:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"; cd "$REPO"

d=runs/clashguid_nprobe_w1_p6_n50
[ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
echo "######## probe: w=1.0 site=P6 n=50 (bisecting the n=100 OOM) $(date +%H:%M:%S)"
RUN_DIR="$REPO/$d" \
CONFIG='../configs/mhc1_eval_basin_7dyn.yaml' \
EXTRA_ARGS="pretrained=$REPO/data/assets/boltz1_conf.ckpt validation_only=true disable_checkpoint=true model.validation_args.diffusion_samples=50" \
BOLTZ_KEYED_NOISE=1 BOLTZ_BOND_PROJECT=resid BOLTZ_BOND_SIGMA_MAX=30 \
BOLTZ_CLASH_GUIDANCE_W=1.0 BOLTZ_CLASH_GUIDANCE_SITE=1 BOLTZ_CLASH_GUIDANCE_TAU=0.1 \
BOLTZ_CLASH_GUIDANCE_SIGMA_MIN=0 BOLTZ_CLASH_GUIDANCE_SIGMA_MAX=30 \
STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261222 \
    bash scripts/ls6_clashguid_pilot.slurm
rc=$?
echo "probe finished rc=$rc $(date)"
ls -la "$d/structures/7dyn/coords.npz" 2>&1
grep -c "ran out of memory" logs/nprobe50.${SLURM_JOB_ID:-x}.out 2>/dev/null
exit $rc
