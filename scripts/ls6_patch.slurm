#!/bin/bash
#SBATCH -J mhc1-patch
#SBATCH -o logs/patch.%j.out
#SBATCH -e logs/patch.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003
#
# Causal activation patching across the trunk-to-diffusion boundary.
#
# ORDER OF OPERATIONS. --shapes-only runs FIRST and is cheap: it captures the boundary
# tensors on both states, prints their shapes, prints the token correspondence, and
# reports the relative L2 of the donor difference per tensor. If a tensor's donor delta
# is ~0 then patching it cannot do anything and a null from it would say nothing -- the
# exact trap the conditioning arms fell into. Only if that passes does sampling run.
set -euo pipefail
cd "$WORK/mhc1-boltz"
source .venv-ls6/bin/activate

# Required by the script itself, which refuses to run without it: an unkeyed pair would
# confound the patch with a noise re-draw worth 0.171 A run-to-run on these records.
export BOLTZ_KEYED_NOISE=1

PAIR="${PATCH_PAIR:-4nny:4nnx}"
CKPT="${PATCH_CKPT:-data/assets/boltz1_conf.ckpt}"
CONFIG="${PATCH_CONFIG:-configs/mhc1_eval_phosbench_4nn3fq_s50.yaml}"
TRUTH="${PATCH_TRUTH_ARM:-capeval_zeroshot_4nny-4nnx_s20261214_keyed_3fqB}"
OUT="${PATCH_OUT:-runs/eval_val99}"
SAMPLES="${PATCH_SAMPLES:-10}"

echo "######## $(date)  pair=$PAIR ckpt=$CKPT"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
python -c "import torch;print('torch',torch.__version__,'cuda',torch.version.cuda)"

echo; echo "######## 1. boundary and correspondence (no diffusion)"
python -I scripts/analysis/patch_trunk_to_diffusion.py \
    --pair "$PAIR" --ckpt "$CKPT" --config "$CONFIG" --shapes-only

if [ "${PATCH_STAGE:-all}" = "shapes" ]; then
  echo; echo "######## PATCH_STAGE=shapes: stopping after the gate, as asked."
  echo "######## done rc=0  $(date)"
  exit 0
fi

echo; echo "######## 2. patch conditions, one tensor at a time"
python -I scripts/analysis/patch_trunk_to_diffusion.py \
    --pair "$PAIR" --ckpt "$CKPT" --config "$CONFIG" \
    --tensors "${PATCH_TENSORS:-each}" --samples "$SAMPLES" --out "$OUT" \
    --n-random "${PATCH_NRANDOM:-1}" \
    --subsets "${PATCH_SUBSETS:-0}" --z-block "${PATCH_ZBLOCK:-diag}"

echo; echo "######## 3. recovery against the true differential"
# The truth arm must hold BOTH records: the frame and truth_B come from it.
if [ ! -d "$OUT/$TRUTH/structures" ]; then
  echo "!! truth arm $OUT/$TRUTH has no structures/ -- recovery cannot be scored"
  exit 3
fi
python -I scripts/analysis/patch_recovery.py \
    --root "$OUT" --pair "$PAIR" --truth-arm "$TRUTH"

echo; echo "######## done rc=0  $(date)"
