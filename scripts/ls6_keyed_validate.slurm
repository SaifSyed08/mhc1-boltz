#!/bin/bash
#----------------------------------------------------------------------------
# Validate the keyed-noise code path BEFORE any science runs on it.
#
# One job, three arms, deliberately on ONE node so that bit-identity
# comparisons are not confounded by a different GPU. Each arm is the full
# 21-record phosbench split at 10 diffusion samples, i.e. exactly the
# configuration of job 3674992 (`runs/eval_val99/pb_off`), which is the run every
# current report is built on.
#
#   keyed_off    BOLTZ_KEYED_NOISE=0  -> MUST reproduce pb_off bit-for-bit.
#                This is the inertness claim the fifth patch state rests on:
#                that declaring keyed-noise changes nothing for every job that
#                does not ask for it. If this arm differs from pb_off by one
#                coordinate, the state is NOT inert and every other arm in the
#                project that runs from here is suspect.
#
#   keyed_on_r1  BOLTZ_KEYED_NOISE=1
#   keyed_on_r2  BOLTZ_KEYED_NOISE=1  -> MUST equal keyed_on_r1 bit-for-bit.
#                Determinism through the real sampler, not just through the
#                module's unit tests. This is specifically the check that the
#                per-call key recomputation is correct: the first version of the
#                patch cached keys on the module across sample() calls, so every
#                record after the first silently inherited record 1's atom
#                identities whenever their padded atom counts matched. Twenty-one
#                records in one arm is what exercises that.
#
# The arms are NOT a science comparison -- keyed_on vs keyed_off samples a
# different (equally valid) noise field, so their structures differ and should.
# What is being established is only that the path is inert when off and
# deterministic when on. The state-contrast experiment comes after this passes.
#
# Scored by scripts/score_keyed_validate.py, which prints its own definitions.
#----------------------------------------------------------------------------

#SBATCH -J mhc1-keyed-val
#SBATCH -o logs/keyedval.%j.out
#SBATCH -e logs/keyedval.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"

echo "=============================================================="
echo " keyed-noise validation   $(date)"
echo " host: $(hostname)   job: ${SLURM_JOB_ID:-none}"
echo "=============================================================="

# Fail loudly if the repo module the patch depends on is missing, rather than
# discovering it 200 denoising steps in.
if [ ! -f src/keyed_noise.py ]; then
    echo "!! src/keyed_noise.py is missing; the patch would refuse at runtime."
    exit 1
fi
python3 -I tests/test_keyed_noise.py || {
    echo "!! keyed_noise unit properties do not hold on this machine; refusing to"
    echo "!! spend GPU time on a field whose own tests fail."
    exit 1
}

rc_all=0
for arm in keyed_off keyed_on_r1 keyed_on_r2; do
    case "$arm" in
        keyed_off) export BOLTZ_KEYED_NOISE=0 ;;
        *)         export BOLTZ_KEYED_NOISE=1 ;;
    esac
    echo
    echo "######## arm=$arm  BOLTZ_KEYED_NOISE=$BOLTZ_KEYED_NOISE  $(date +%H:%M:%S)"
    # Same config, seed, dump setting and checkpoint as job 3674992 (pb_off).
    # BOLTZ_SEED is stated explicitly rather than left to the default, because a
    # number quoted beside a seed must come from a stamped seed and not from
    # "the default probably produced the existing data".
    EVAL_CONFIG=../configs/mhc1_eval_phosbench21.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all \
    BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc_all=1; }
done

echo
echo "######## arms finished, rc=$rc_all  $(date)"
for arm in keyed_off keyed_on_r1 keyed_on_r2; do
    d="runs/eval_val99/$arm/structures"
    n=$(ls "$d" 2>/dev/null | wc -l)
    echo "  $arm: $n record dirs"
    # "COMPLETED" does not mean it did the work. 21 is the expected count.
    [ "$n" -eq 21 ] || { echo "  !! expected 21 records in $arm"; rc_all=1; }
done

echo
echo "######## scoring"
python3 -I scripts/score_keyed_validate.py || rc_all=1
exit $rc_all
