#!/bin/bash
#SBATCH -J mhc1-captest
#SBATCH -p gpu-a100
#SBATCH -A MCB26003
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -o logs/captest.%j.out
#SBATCH -e logs/captest.%j.err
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
ARMS="${CAP_ARMS:-zeroshot ordinary diff both sham}"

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
  out="runs/captest/${arm}_$(echo "$PAIR" | tr ',' '-')_s${SEED}"
  python3 -I scripts/finetune_capacity.py --arm "$arm" --pair "$PAIR" --steps "$STEPS" \
    --lr "$LR" --sigma "$SIGMA" --seed "$SEED" --out "$out" \
    --zeroshot-reps "${CAP_ZS_REPS:-20}" 2>&1
  a=$?
  [ $a -eq 0 ] || { echo "!! arm $arm exited $a"; rc=1; }
  [ -s "$out/trainlog.json" ] || { echo "!! arm $arm wrote no trainlog.json"; rc=1; }
done

# Execution assertions, not configuration banners (the blocker-12 lesson): every arm must
# have reported a real step, and the zeroshot arm must have reported none.
for arm in $ARMS; do
  out="runs/captest/${arm}_$(echo "$PAIR" | tr ',' '-')_s${SEED}"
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
