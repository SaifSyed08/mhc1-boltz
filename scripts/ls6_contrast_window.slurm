#!/bin/bash
# ======================================================================
# CONTRAST GUIDANCE, HIGH-SIGMA WINDOW ONLY (exploratory; labelled as such).
#
# WHY. Amplification (job 3676167, reports/RESULT_contrast_amplification_moves_the_peptide_
# and_breaks_the_bonds.md) raised post-cutoff recovery ~3x but cut chemically intact
# samples from 36% (w=0) to 14/8/6% (w=1/2/4). The pilot placed the signal at sigma > ~100
# and ~0 below sigma 1. Guiding only where sigma >= 30 leaves the low-sigma steps free to
# restore bond geometry.
#
# SUCCESS, written before any arm runs:
#   (a) the post-cutoff gain survives: 7ciq/7cir and 7ciq/7dyn recovered stays above its w=0
#       value (0.071, 0.086), AND
#   (b) intact samples stay near the w=0 level (142/400 = 36%); below ~25% is a failure, AND
#   (c) controls stay quiet: |dpred| responsive/control ratio >= 2.0.
# Anything else is a negative, and the answer is to teach the model.
# The w=0 and unguided baselines already exist at the same 50 samples and seed.
# ======================================================================
#SBATCH -J mhc1-ctwin
#SBATCH -o logs/ctwin.%j.out
#SBATCH -e logs/ctwin.%j.err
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
for W in 2 4 8; do
    arm="ctwin_w$W"
    d="runs/eval_val99/$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"      # never let the driver skip an arm
    echo; echo "######## arm=$arm  w=$W  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 \
    BOLTZ_CONTRAST_SIGMA_MIN=30 BOLTZ_CONTRAST_PAIRS="$PAIRS" BOLTZ_CONTRAST_W="$W" BOLTZ_CONTRAST_FEATS="$FEATS" \
    EVAL_CONFIG=../configs/mhc1_eval_phosbench_b8_s50.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc=1; }
    n=$(ls "$d/structures" 2>/dev/null | wc -l)
    [ "$n" -eq 8 ] || { echo "!! $arm: $n record dirs, expected 8"; rc=1; }
    # the scorer needs both members of a pair in one arm dir: link the unmodified records
    for r in $AIDS; do ln -sfn "$REPO/runs/eval_val99/typing_off/structures/$r" "$d/structures/$r"; done
done

echo; echo "######## SCORING (A records are the unguided typing_off records, linked in)"
for W in 2 4 8; do
    arm="ctwin_w$W"
    echo; echo "================ $arm  gated (quoted)"
    python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" --chem-gate || rc=1
    echo "---------------- $arm  ungated (always beside the gated one)"
    python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" || rc=1
    echo "---------------- $arm  chemistry"
    python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" --ids data/processed/phosbench_B10.txt --max-show 2 2>/dev/null | tail -3
done
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
