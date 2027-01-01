#!/bin/bash
#----------------------------------------------------------------------------
# THE PRE-REGISTERED PILOT (reports/PLAN_clash_guidance_pilot.md): w in {0, 0.1, 0.3,
# 1.0} x site in {1 (P6), 0 (P4 negative control)}, n=20 per arm, 7DYN only, tau fixed
# from the separate tau pre-check (scripts/ls6_clashguid_tau_check.slurm), ONE seed
# held fixed across every arm so the noise/rotation draw is not a confound (the plan's
# own explicit requirement). Sampling only -- scoring (score_phosbench.py,
# check_backbone_geometry.py against these 8 arm directories) is a separate step run
# after, against real output, not assumed here.
#----------------------------------------------------------------------------
#SBATCH -J mhc1-cgsweep
#SBATCH -o logs/cgsweep.%j.out
#SBATCH -e logs/cgsweep.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"; cd "$REPO"

TAU="${PILOT_TAU:?set PILOT_TAU from the tau pre-check before submitting}"
SEED="${PILOT_SEED:-20261222}"

rc=0
for W in 0 0.1 0.3 1.0; do
  for SITE in 1 0; do
    site_name=$([ "$SITE" = "1" ] && echo p6 || echo p4)
    arm="clashguid_pilot_w${W}_${site_name}"
    d="runs/$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
    echo; echo "######## arm=$arm  w=$W  site=$SITE($site_name)  tau=$TAU  n=20  $(date +%H:%M:%S)"
    RUN_DIR="$REPO/$d" \
    CONFIG='../configs/mhc1_eval_basin_7dyn.yaml' \
    EXTRA_ARGS="pretrained=$REPO/data/assets/boltz1_conf.ckpt validation_only=true disable_checkpoint=true model.validation_args.diffusion_samples=20" \
    BOLTZ_KEYED_NOISE=1 BOLTZ_BOND_PROJECT=resid BOLTZ_BOND_SIGMA_MAX=30 \
    BOLTZ_CLASH_GUIDANCE_W="$W" BOLTZ_CLASH_GUIDANCE_SITE="$SITE" BOLTZ_CLASH_GUIDANCE_TAU="$TAU" \
    BOLTZ_CLASH_GUIDANCE_SIGMA_MIN=0 BOLTZ_CLASH_GUIDANCE_SIGMA_MAX=30 \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED="$SEED" \
        bash scripts/ls6_clashguid_pilot.slurm || { echo "!! $arm failed"; rc=1; }
    [ -f "$d/structures/7dyn/coords.npz" ] || { echo "!! $arm: 7dyn dump missing"; rc=1; }
  done
done

# Execution-not-just-configuration assertion (run-hygiene-rules principle 6).
zero=$(grep -c "nudged 0 steps" logs/cgsweep.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "${zero:-0}" -eq 0 ] || { echo "!! some w>0 arm nudged 0 steps -- guidance configured but never ran"; rc=1; }
# Exactly 6 nonzero-w arms (w in {0.1,0.3,1.0} x 2 sites) at 3 DDP ranks each should
# print the setup banner once per call: 18 total. The w=0 arms must print ZERO (the
# module is fully OFF there per config_from_env's w==0.0 check, not merely a no-op
# nudge), since w=0 is the baseline the whole comparison rests on.
banners=$(grep -c "^\[clashguid\] w=" logs/cgsweep.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "${banners:-0}" -eq 18 ] || { echo "!! expected exactly 18 [clashguid] setup banners (6 nonzero-w arms x 3 ranks), got ${banners:-0}"; rc=1; }
echo "pilot sweep finished rc=$rc $(date)"
exit $rc
