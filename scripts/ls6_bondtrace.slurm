#!/bin/bash
# ======================================================================
# WHERE IN THE DIFFUSION DOES THE PROJECTION DO ITS WORK?
#
# The whole-residue projection corrects by up to 20 A in a single step at w=4 and 9 A at w=2
# (RESULT_whole_residue_projection.md). A correction that large is either repairing damage spread
# over the trajectory, or acting where sigma is huge and the coordinates barely mean anything --
# and only the second case would justify a sigma-dependent guidance schedule. This records, for
# EVERY projected step, the correction split by sigma and by atom class (receptor / peptide
# backbone / peptide side chain / phosphate), normalised against the model's own denoising step at
# that sigma, with the unguided arm (w=0) as the baseline.
#
# Cheap by design: 2 records, 5 samples. The trace is a diagnostic, not an arm -- it prints
# per-step magnitudes and nothing downstream is scored from this run.
# BOLTZ_BOND_TRACE=1 adds printing only; tests/test_residue_projection.py X3/X4 assert the traced
# path returns coordinates identical to the untraced one.
# ======================================================================
#SBATCH -J mhc1-btrace
#SBATCH -o logs/btrace.%j.out
#SBATCH -e logs/btrace.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 01:30:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"; cd "$REPO"
source "$REPO/scripts/ls6_env.sh"
source "$REPO/.venv-ls6/bin/activate"
FEATS="$WORK/ct_feats"
PAIRS="7cir:7ciq,7dyn:7ciq"
echo "bond trace $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"
python3 -I tests/test_residue_projection.py | tail -1 | grep -q "every mutant was caught" \
    || { echo "!! residue_projection tests fail"; exit 1; }
grep -q "_bond_module" boltz-src/src/boltz/model/modules/diffusion.py || { echo "!! patch missing"; exit 1; }

rc=0
for W in 0 2 4; do
    arm="btrace_w$W"; d="runs/eval_val99/$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
    echo; echo "######## arm=$arm  w=$W  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 BOLTZ_BOND_TRACE=1 \
    BOLTZ_BOND_PROJECT=resid BOLTZ_BOND_SIGMA_MAX=30 \
    BOLTZ_CONTRAST_PAIRS="$PAIRS" BOLTZ_CONTRAST_W="$W" BOLTZ_CONTRAST_FEATS="$FEATS" \
    EVAL_CONFIG=../configs/mhc1_eval_phosbench_tr2_s5.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc=1; }
    n=$(grep -c "^\[bondtrace\]" logs/btrace.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
    echo "[bondtrace] cumulative trace lines: $n"
done
tot=$(grep -c "^\[bondtrace\]" logs/btrace.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$tot" -ge 100 ] || { echo "!! only $tot trace lines; the trace did not run"; rc=1; }
nan=$(grep -c "sigma=nan" logs/btrace.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$nan" -eq 0 ] || { echo "!! $nan trace lines could not read sigma from the sampler frame"; rc=1; }
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
