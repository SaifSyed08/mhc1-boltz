#!/bin/bash
#----------------------------------------------------------------------------
# TAU PRE-CHECK for the clash-guidance pilot (reports/PLAN_clash_guidance_pilot.md,
# "Sweep tau on the pilot's smallest arm before committing to one value for the full
# sweep"). Fixed w=0.1 (the smallest nonzero arm), site_ordinal=1 (P6, the arm expected
# to work), n=5 per tau (cheap: this picks a value, it does not itself report a result).
# Same fixed seed as every other arm in this pilot, so this is not itself a confound.
#----------------------------------------------------------------------------
#SBATCH -J mhc1-taucheck
#SBATCH -o logs/taucheck.%j.out
#SBATCH -e logs/taucheck.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:30:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"; cd "$REPO"

rc=0
for TAU in 0.1 0.5 2.0; do
    arm="tau_${TAU}"
    d="runs/clashguid_taucheck_$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
    echo; echo "######## arm=$arm  w=0.1  site=1(P6)  tau=$TAU  n=5  $(date +%H:%M:%S)"
    RUN_DIR="$REPO/$d" \
    CONFIG='../configs/mhc1_eval_basin_7dyn.yaml' \
    EXTRA_ARGS="pretrained=$REPO/data/assets/boltz1_conf.ckpt validation_only=true disable_checkpoint=true model.validation_args.diffusion_samples=5" \
    BOLTZ_KEYED_NOISE=1 BOLTZ_BOND_PROJECT=resid BOLTZ_BOND_SIGMA_MAX=30 \
    BOLTZ_CLASH_GUIDANCE_W=0.1 BOLTZ_CLASH_GUIDANCE_SITE=1 BOLTZ_CLASH_GUIDANCE_TAU="$TAU" \
    BOLTZ_CLASH_GUIDANCE_SIGMA_MIN=0 BOLTZ_CLASH_GUIDANCE_SIGMA_MAX=30 \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261222 \
        bash scripts/ls6_clashguid_pilot.slurm || { echo "!! $arm failed"; rc=1; }
done
# Execution-not-just-configuration assertion (run-hygiene-rules principle 6): require
# every arm to report nonzero nudged steps, not just a configuration banner.
zero=$(grep -c "nudged 0 steps" logs/taucheck.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "${zero:-0}" -eq 0 ] || { echo "!! some arm nudged 0 steps -- guidance was configured but never ran"; rc=1; }
exit $rc
