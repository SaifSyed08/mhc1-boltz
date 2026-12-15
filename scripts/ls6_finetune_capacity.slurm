#!/bin/bash
#SBATCH -J mhc1-captest
#SBATCH -p gpu-a100
#SBATCH -A MCB26003
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -o logs/captest.%A_%a.out
#SBATCH -e logs/captest.%A_%a.err
set -uo pipefail
cd "$WORK/mhc1-boltz" || exit 1
source .venv-ls6/bin/activate
rc=0

# CAPACITY TEST: can a paired differential loss fit ONE family at all?
# Pre-registered in reports/PLAN_finetune_track.md section B. Arm `ordinary` is the one
# that can kill the idea: if plain structure loss moves the differential ratio just as
# far, the paired loss is unnecessary machinery.
PAIR="${CAP_PAIR:-4nny,4nnx}"
STEPS="${CAP_STEPS:-200}"
LR="${CAP_LR:-1e-5}"
SIGMA="${CAP_SIGMA:-sampled}"
SEED="${CAP_SEED:-20261214}"
ARMS="${CAP_ARMS:-zeroshot ft mask diff both sham maskshift}"

# ONE ARM PER ARRAY TASK. The arms ran sequentially in one job until the arithmetic was
# actually done: 200 steps x ~19 s is ~63 min per arm, and seven arms plus their selftests
# and ladders is ~7.5 h against a 4 h walltime. That job would have been killed after about
# three arms -- and the first three in list order are zeroshot, ft and mask, i.e. precisely
# the arms that do NOT test the hypothesis. A partial table would have looked like a result.
#
# As an array each task trains one arm with its own walltime, the tasks run concurrently, and
# a failure in one arm no longer takes the others with it. Total GPU time is unchanged.
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  ALL_ARMS=($ARMS)
  if [ "$SLURM_ARRAY_TASK_ID" -ge "${#ALL_ARMS[@]}" ]; then
    echo "!! array task $SLURM_ARRAY_TASK_ID but only ${#ALL_ARMS[@]} arms: submit with"
    echo "   --array=0-$(( ${#ALL_ARMS[@]} - 1 ))"
    exit 2
  fi
  ARMS="${ALL_ARMS[$SLURM_ARRAY_TASK_ID]}"
  echo "######## array task $SLURM_ARRAY_TASK_ID of ${#ALL_ARMS[@]}: arm=$ARMS"
fi

# WALLTIME AND MEMORY, both estimated rather than measured, so both are generous.
# Each step runs TWO full forward passes and keeps BOTH graphs alive, because the paired
# loss depends on both members -- peak activation memory is therefore roughly double an
# ordinary training step on a 395-token / 3200-atom complex with a 2048-deep MSA. If this
# OOMs, the first thing to try is CAP_STEPS with a smaller count to confirm the step works
# at all, then gradient checkpointing, then MSA depth; do NOT reach for a smaller sigma
# window, which changes the experiment rather than its cost.
echo "######## capacity test  pair=$PAIR steps=$STEPS lr=$LR sigma=$SIGMA seed=$SEED"
echo "######## arms: $ARMS"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true

# SELFTEST FIRST, always. One step with every gate, on the real model, before any arm
# spends an hour. A failure here is a bug in the harness, not a result.
# One step of EVERY arm, not just one arm: each arm takes a different branch through the
# loss (Boltz's structure loss, L_diff, their sum, the permuted-target sham), so a selftest
# of a single arm would let an arm-specific bug surface an hour into training instead of in
# the first minute.
echo "######## selftest: one step of every arm"
for arm in $ARMS; do
  echo "---- selftest arm=$arm"
  python3 -I scripts/finetune_capacity.py --arm "$arm" --pair "$PAIR" --seed "$SEED" \
    --sigma "$SIGMA" --out "runs/captest/selftest_$arm" --selftest 2>&1
  st=$?
  if [ $st -ne 0 ]; then
    echo "!! selftest FAILED for arm=$arm (rc=$st); refusing to run any training arm"
    exit 1
  fi
done
echo "######## selftest passed for every arm"

for arm in $ARMS; do
  echo "######## arm=$arm  pair=$PAIR  seed=$SEED  $(date +%H:%M:%S)"
  # CAP_TAG keeps a re-run from overwriting an existing arm WITHOUT changing the seed. The
  # seed must stay fixed: `sham` and `diff` are compared step by step on identical sigmas and
  # identical keyed noise, and a new seed would break the pairing the comparison rests on.
  out="runs/captest/${arm}_$(echo "$PAIR" | tr ',' '-')_s${SEED}${CAP_TAG:-}"
  # REFUSE to overwrite a finished arm. A re-run that silently replaces a completed
  # final.ckpt destroys the only copy of a result that cost GPU hours, and the loss is not
  # visible until someone tries to re-read it. Pass CAP_TAG to run a variant alongside.
  if [ -f "$out/final.ckpt" ] && [ -z "${CAP_FORCE:-}" ]; then
    echo "!! $out/final.ckpt already exists. Set CAP_TAG=<suffix> to run a variant alongside"
    echo "   it, or CAP_FORCE=1 to overwrite deliberately. Refusing."
    rc=1; continue
  fi
  python3 -I scripts/finetune_capacity.py --arm "$arm" --pair "$PAIR" --steps "$STEPS" \
    --lr "$LR" ${CAP_COND_LR:+--cond-lr "$CAP_COND_LR"} ${CAP_DIFF_SCALE:+--diff-scale "$CAP_DIFF_SCALE"} \
    --sigma "$SIGMA" --seed "$SEED" --out "$out" \
    ${CAP_FREEZE:+--freeze "$CAP_FREEZE"} \
    --zeroshot-reps "${CAP_ZS_REPS:-20}" 2>&1
  a=$?
  if [ $a -ne 0 ]; then
    echo "!! arm $arm exited $a"
    grep -qiE "out of memory|CUDA error" "logs/captest.${SLURM_JOB_ID:-x}.out" 2>/dev/null \
      && echo "!! ...and the log mentions an OOM: each step holds TWO backward graphs, so this arm needs less memory per step, not a different experiment"
    rc=1
  fi
  [ -s "$out/trainlog.json" ] || { echo "!! arm $arm wrote no trainlog.json"; rc=1; }
done

# Execution assertions, not configuration banners (the blocker-12 lesson): every arm must
# have reported a real step, and the zeroshot arm must have reported none.
for arm in $ARMS; do
  # CAP_TAG keeps a re-run from overwriting an existing arm WITHOUT changing the seed. The
  # seed must stay fixed: `sham` and `diff` are compared step by step on identical sigmas and
  # identical keyed noise, and a new seed would break the pairing the comparison rests on.
  out="runs/captest/${arm}_$(echo "$PAIR" | tr ',' '-')_s${SEED}${CAP_TAG:-}"
  # REFUSE to overwrite a finished arm. A re-run that silently replaces a completed
  # final.ckpt destroys the only copy of a result that cost GPU hours, and the loss is not
  # visible until someone tries to re-read it. Pass CAP_TAG to run a variant alongside.
  if [ -f "$out/final.ckpt" ] && [ -z "${CAP_FORCE:-}" ]; then
    echo "!! $out/final.ckpt already exists. Set CAP_TAG=<suffix> to run a variant alongside"
    echo "   it, or CAP_FORCE=1 to overwrite deliberately. Refusing."
    rc=1; continue
  fi
  n=$(python3 -c "import json,sys;print(len(json.load(open('$out/trainlog.json'))['log']))" 2>/dev/null || echo -1)
  if [ "$arm" = "zeroshot" ]; then
    # The null arm MEASURES without stepping, so it must log reps -- logging zero would
    # mean the report cannot print the null beside the trained arms.
    [ "$n" -eq "${CAP_ZS_REPS:-20}" ] || { echo "!! zeroshot arm logged $n reps, expected ${CAP_ZS_REPS:-20}"; rc=1; }
  else
    [ "$n" -eq "$STEPS" ] || { echo "!! arm $arm logged $n steps, expected $STEPS"; rc=1; }
  fi
  echo "[check] $arm: $n logged steps"
done

echo "######## done rc=$rc $(date +%H:%M:%S)"
exit $rc
