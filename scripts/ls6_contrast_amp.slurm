#!/bin/bash
# ======================================================================
# CONTRAST GUIDANCE: AMPLIFICATION AT SEVERAL STRENGTHS.
#
# WHY THIS RUNS. The pilot (job 3676127, w=0) scored GO under its pre-registered
# rule: the same-x_t difference D_B - D_A has positive late-window projection for
# both post-cutoff responsive pairs and 3/3 responsive, and 2.26x the controls'
# |dpred|. But its own inertness check FAILED (0/8 records identical to the
# typing_off baseline, max 75.7 A), and the margins are small (post-cutoff late
# projection 0.049 and 0.013 A, vs 0.310 for the TRAIN pair 4nny/4nnx). So the GO
# is provisional until two things are settled, both by this job:
#
#   INERTNESS. The pilot drew 10 samples and compared against the first 10 of a
#   50-sample baseline. Either (a) guidance at w=0 is not inert, or (b) sample
#   k's noise depends on how many samples were drawn. The w0 arm below uses 50
#   samples, the SAME count as typing_off, so if it is not bit-identical the
#   cause is (a) and everything here is untrustworthy. If it IS identical, the
#   pilot's mismatch was (b) and guidance is inert.
#
#   AMPLIFICATION. Arms w = 1, 2, 4 (all sigma, all shared atoms, mean
#   translation removed). Every arm uses the same keyed noise and seed, so arm
#   differences are the guidance and nothing else.
#
# WHAT WOULD MAKE ME CALL IT A FAILURE (before any number exists):
#   * w0 differs from typing_off                          -> guidance not inert.
#   * recovery rises with w on the responsive pairs only because the CONTROLS
#     (7rzj, 7s8a, 7s7f, 3fqx) start moving too           -> not specific.
#   * chemical validity (bond gate) falls as w rises      -> damage traded for a
#     headline; the gated table is the quoted one.
#   * post-cutoff pairs (7ciq/7cir, 7ciq/7dyn) do not improve while only the
#     train pair 4nny/4nnx does                            -> recall, not
#     generalisation.
# 4no2 and 5ieh are NOT guided: the guard refuses them (the unmodified partner
# resolves atoms the phospho record lacks). That is a coverage limit, reported.
#
# COST. 4 arms x 8 records x 50 samples, ~2x per sample for the partner pass.
# ======================================================================
#SBATCH -J mhc1-ctamp
#SBATCH -o logs/ctamp.%j.out
#SBATCH -e logs/ctamp.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 08:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"; cd "$REPO"
FEATS="$WORK/ct_feats"
PAIRS="7cir:7ciq,7dyn:7ciq,7rzj:7rzd,7s8a:7s8f,7s7f:7s7e,4nnx:4nny,3fqu:3fqt,3fqx:3fqw"
BIDS="7cir 7dyn 7rzj 7s8a 7s7f 4nnx 3fqu 3fqx"
AIDS="7ciq 7rzd 7s8f 7s7e 4nny 3fqt 3fqw"
echo "contrast amplification $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

python3 -I scripts/check_chem_validity.py --self-test || { echo "!! gate self-test failed"; exit 1; }
python3 -I tests/test_keyed_noise.py >/dev/null || { echo "!! keyed_noise properties fail"; exit 1; }
python3 -I tests/test_contrast_guidance.py | tail -1 | grep -q "every mutant was caught" || { echo "!! contrast_guidance properties fail"; exit 1; }
grep -q "_ct_context" boltz-src/src/boltz/model/model.py || { echo "!! contrast patch not applied"; exit 1; }
[ "$(ls $FEATS/*.pt 2>/dev/null | wc -l)" -eq 21 ] || { echo "!! need 21 feature files in $FEATS"; exit 1; }
test -f runs/eval_val99/typing_off/structures/7ciq/coords.npz || { echo "!! baseline typing_off missing"; exit 1; }
n0=$(python3 -I -c "import numpy as np;print(np.load('runs/eval_val99/typing_off/structures/7ciq/coords.npz')['pred'].shape[0])")
[ "$n0" -eq 50 ] || { echo "!! baseline has $n0 samples, expected 50"; exit 1; }

rc=0
for W in 0 2 1 4; do
    arm="ctamp_w$W"
    d="runs/eval_val99/$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"      # never let the driver skip an arm
    echo; echo "######## arm=$arm  w=$W  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 \
    BOLTZ_CONTRAST_PAIRS="$PAIRS" BOLTZ_CONTRAST_W="$W" BOLTZ_CONTRAST_FEATS="$FEATS" \
    EVAL_CONFIG=../configs/mhc1_eval_phosbench_b8_s50.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc=1; }
    n=$(ls "$d/structures" 2>/dev/null | wc -l)
    [ "$n" -eq 8 ] || { echo "!! $arm: $n record dirs, expected 8"; rc=1; }
    if [ "$W" = 0 ]; then
        echo "---- INERTNESS: w0 at 50 samples vs typing_off at 50 samples"
        python3 -I scripts/check_pilot_inert.py "$d" runs/eval_val99/typing_off $BIDS \
            && echo "INERT: guidance at w=0 is a no-op; the pilot mismatch was the sample count." \
            || { echo "!! GUIDANCE IS NOT INERT AT w=0. Nothing below can be trusted."; rc=1; }
    fi
    # the scorer needs both members of a pair in one arm dir: link the unmodified records
    for r in $AIDS; do ln -sfn "$REPO/runs/eval_val99/typing_off/structures/$r" "$d/structures/$r"; done
done

echo; echo "######## SCORING (A records are the unguided typing_off records, linked in)"
for W in 0 1 2 4; do
    arm="ctamp_w$W"
    echo; echo "================ $arm  gated (quoted)"
    python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" --chem-gate || rc=1
    echo "---------------- $arm  ungated (always beside the gated one)"
    python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" || rc=1
    echo "---------------- $arm  chemistry"
    python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" --ids data/processed/phosbench_B10.txt --max-show 2 2>/dev/null | tail -3
done
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
