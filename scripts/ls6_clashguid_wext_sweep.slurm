#!/bin/bash
#----------------------------------------------------------------------------
# EXTENSION of the pre-registered pilot (reports/PLAN_clash_guidance_pilot.md):
# w in {1.5, 2.0, 3.0} x site in {1 (P6), 0 (P4 negative control)}, n=20 per arm,
# 7DYN only, same tau/seed as the original w in {0,0.1,0.3,1.0} sweep, so this is a
# direct continuation of that curve, not a new comparison. Staying under w=4, which
# is the documented failure point for the OTHER additive guidance mechanism in this
# project (contrast guidance; RESULT_contrast_amplification_moves_the_peptide_and_
# breaks_the_bonds.md) -- not assumed safe for clash guidance specifically, which is
# exactly why check_backbone_geometry.py's independent flags are scored after, per
# the plan's own addendum requirement, not just RMSD/clash-clearance.
#----------------------------------------------------------------------------
#SBATCH -J mhc1-wext
#SBATCH -o logs/wext.%j.out
#SBATCH -e logs/wext.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"; cd "$REPO"

TAU="0.1"
SEED="20261222"

rc=0
for W in 1.5 2.0 3.0; do
  for SITE in 1 0; do
    site_name=$([ "$SITE" = "1" ] && echo p6 || echo p4)
    arm="clashguid_wext_w${W}_${site_name}"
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

echo "=== scoring: RMSD ==="
python3 scripts/score_phosbench.py \
  runs/clashguid_pilot_w0_p6 runs/clashguid_pilot_w0.1_p6 runs/clashguid_pilot_w0.3_p6 runs/clashguid_pilot_w1.0_p6 \
  runs/clashguid_wext_w1.5_p6 runs/clashguid_wext_w2.0_p6 runs/clashguid_wext_w3.0_p6 \
  2>&1 || echo "!! score_phosbench invocation failed, check its actual CLI"

echo "=== scoring: independent backbone geometry gate ==="
python3 scripts/check_backbone_geometry.py 7dyn \
  runs/clashguid_pilot_w0_p6 runs/clashguid_wext_w1.5_p6 runs/clashguid_wext_w2.0_p6 runs/clashguid_wext_w3.0_p6 \
  2>&1 || echo "!! check_backbone_geometry invocation failed, check its actual CLI"

echo "w-extension sweep finished rc=$rc $(date)"
exit $rc
