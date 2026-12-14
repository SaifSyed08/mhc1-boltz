#!/bin/bash
# ======================================================================
# CONTRAST GUIDANCE PILOT (w = 0): does the same-x_t denoiser difference point
# the right way?  No amplification is applied. The partner's denoiser is evaluated
# on the guided record's OWN noisy coordinates at every step and the two denoised
# predictions are logged, so the pilot measures the signal guidance WOULD amplify.
#
# WHY THIS BEFORE AMPLIFYING. If D_B - D_A does not point at the crystal
# displacement, scaling it by w scales noise, and every amplification arm would be
# a confident negative about an experiment that could not have worked. The
# decision rule is pre-registered in scripts/score_contrast_pilot.py and is not
# to be edited after the data is read.
#
# THREE STAGES, each verified before the next spends anything:
#   0. tests            contrast + keyed-noise properties, validity-gate self-test
#   1. dump pass        ONE sample, all 21 records, saves each record's features so
#                       a guided record can load its partner's. Sampler output is
#                       discarded. Cheap.
#   2. pilot            the 10 phosphorylated records, 10 samples, w=0, with the
#                       per-step log. A records are NOT rerun: their baseline is
#                       runs/eval_val99/typing_off (keyed noise, 50 samples, same
#                       seed), and the inertness check below confirms nothing
#                       about them changed.
# ======================================================================
#SBATCH -J mhc1-ct-pilot
#SBATCH -o logs/ctpilot.%j.out
#SBATCH -e logs/ctpilot.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
FEATS="$WORK/ct_feats"
LOG="$REPO/runs/ct_pilot_log"

echo "=============================================================="
echo " contrast guidance pilot   $(date)   job ${SLURM_JOB_ID:-none}   $(hostname)"
echo "=============================================================="

# ---- stage 0 ---------------------------------------------------------------
python3 -I tests/test_contrast_guidance.py | tail -1 | grep -q "every mutant was caught" || {
    echo "!! contrast guidance unit tests do not hold; refusing to spend GPU time."; exit 1; }
python3 -I tests/test_keyed_noise.py >/dev/null || {
    echo "!! keyed noise properties do not hold; refusing."; exit 1; }
python3 -I scripts/check_chem_validity.py --self-test >/dev/null || {
    echo "!! validity gate self-test failed; refusing."; exit 1; }
grep -q "_ct_context" boltz-src/src/boltz/model/model.py || {
    echo "!! contrast patch is NOT applied to boltz-src; every arm would be inert."; exit 1; }
test -f "$REPO/runs/eval_val99/typing_off/structures/7ciq/coords.npz" || {
    echo "!! baseline arm typing_off is missing; the A records have no reference."; exit 1; }

# ---- stage 1: dump features ------------------------------------------------
echo; echo "######## stage 1: feature dump  $(date +%H:%M:%S)"
# The shared eval driver SKIPS an arm whose run directory exists ("already done"), which
# would leave $FEATS empty after the rm below. Move any stale run dirs aside first so the
# dump pass always actually runs. (Cost us job 3676126: skip + rm = zero feature files.)
for arm in ct_dump ct_pilot; do
    d="$REPO/runs/eval_val99/$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
done
rm -rf "$FEATS"; mkdir -p "$FEATS"
BOLTZ_KEYED_NOISE=1 \
BOLTZ_CONTRAST_DUMPFEATS="$FEATS" BOLTZ_CONTRAST_DUMP_IDS=all \
EVAL_CONFIG=../configs/mhc1_eval_phosbench21_s1.yaml \
EVAL_CKPTS="ct_dump:data/assets/boltz1_conf.ckpt" \
STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261208 \
BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
    bash scripts/ls6_eval_val99.slurm || { echo "!! dump pass failed"; exit 1; }
n=$(ls "$FEATS"/*.pt 2>/dev/null | wc -l)
echo "feature files: $n (expect 21)"
[ "$n" -eq 21 ] || { echo "!! expected 21 feature files"; exit 1; }

# ---- stage 2: pilot --------------------------------------------------------
PAIRS="7cir:7ciq,7dyn:7ciq,7rzj:7rzd,7s8a:7s8f,7s7f:7s7e,4nnx:4nny,3fqu:3fqt,3fqx:3fqw"
echo; echo "######## stage 2: pilot w=0  $(date +%H:%M:%S)"
rm -rf "$LOG"
BOLTZ_KEYED_NOISE=1 \
BOLTZ_CONTRAST_PAIRS="$PAIRS" BOLTZ_CONTRAST_W=0 \
BOLTZ_CONTRAST_FEATS="$FEATS" BOLTZ_CONTRAST_LOG="$LOG" BOLTZ_CONTRAST_LOG_EVERY=5 \
EVAL_CONFIG=../configs/mhc1_eval_phosbench_b10.yaml \
EVAL_CKPTS="ct_pilot:data/assets/boltz1_conf.ckpt" \
STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261208 \
BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
    bash scripts/ls6_eval_val99.slurm || { echo "!! pilot failed"; exit 1; }

echo; echo "######## checks"
echo "[contrast] banners (expect 8, one per guided record): $(grep -c '^\[contrast\]' logs/ctpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null)"
nlog=$(ls "$LOG"/*.npz 2>/dev/null | wc -l)
echo "per-step logs written: $nlog (expect 8)"
[ "$nlog" -eq 8 ] || { echo "!! expected 8 per-step logs"; exit 1; }

echo; echo "######## w=0 must reproduce the unguided keyed baseline"
python3 -I scripts/check_pilot_inert.py runs/eval_val99/ct_pilot runs/eval_val99/typing_off \
    7cir 7dyn 7rzj 7s8a 7s7f 4nnx 3fqu 3fqx || echo "!! see note above; pilot continues so the signal can still be read"

echo; echo "######## scoring"
python3 -I scripts/score_contrast_pilot.py runs/eval_val99/ct_pilot "$LOG" runs/eval_val99/typing_off
echo; echo "######## done  $(date)"
