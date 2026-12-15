#!/bin/bash
#SBATCH -J mhc1-capeval
#SBATCH -p gpu-a100
#SBATCH -A MCB26003
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 03:00:00
#SBATCH -o logs/capeval.%j.out
#SBATCH -e logs/capeval.%j.err
set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO" || exit 1
source "$REPO/.venv-ls6/bin/activate"
rc=0

# SAMPLED EVALUATION of capacity-test checkpoints -- the PRIMARY endpoint proper.
# scripts/finetune_capacity.py reports a proxy computed from single denoised steps. This
# runs each trained arm through the SAME prediction pipeline that produced every baseline
# arm (EVAL_CONFIG + ls6_eval_val99.slurm), so the displacement error and per-state RMSD are
# measured on sampled ensembles and are comparable to the existing numbers.
#
# WHY THE PIPELINE AND NOT A BESPOKE SAMPLER: the `boltz predict` CLI and this hydra path
# disagree on FIVE sampler parameters (boltz-src/src/boltz/main.py:780), and the project has
# already recorded that matching step_scale alone is the trap "because it looks like a fix".
# The capacity checkpoints are built from the same hydra config for the same reason.

CAP_RUNS="${CAP_RUNS:-runs/captest}"
ARMS="${CAPEVAL_ARMS:-}"
PAIR_IDS="${CAPEVAL_IDS:-data/processed/phosbench_fam_4nn.txt}"
# The pair list was hardcoded to 4nny:4nnx, which silently reports ONE pair's displacement no
# matter how many records are sampled -- the failure mode where a generalisation run looks
# complete while measuring only the training pair.
CAPEVAL_PAIRS="${CAPEVAL_PAIRS:-4nny:4nnx}"
CONFIG="${CAPEVAL_CONFIG:-../configs/mhc1_eval_phosbench_fam4nn_s50.yaml}"

if [ -z "$ARMS" ]; then
  echo "!! CAPEVAL_ARMS is required: the arms worth a sampled evaluation are the ones that"
  echo "   beat the zero-motion baseline on the proxy, and deciding that is not this"
  echo "   script's job. Pass e.g. CAPEVAL_ARMS=\"diff_4nny-4nnx_s20261214\"."
  exit 2
fi

echo "######## capacity eval  arms=$ARMS  ids=$PAIR_IDS  pairs=$CAPEVAL_PAIRS  $(date)"
for arm in $ARMS; do
  ck="$CAP_RUNS/$arm/final.ckpt"
  if [ ! -f "$ck" ]; then
    echo "!! $arm: no final.ckpt at $ck"; rc=1; continue
  fi
  out="runs/eval_val99/capeval_$arm"
  [ -e "$out" ] && mv "$out" "${out}_stale_$(date +%s)"
  echo; echo "######## arm=capeval_$arm  ckpt=$ck  $(date +%H:%M:%S)"
  EVAL_CONFIG="$CONFIG" \
  EVAL_CKPTS="capeval_$arm:$ck" \
  STRUCTURE_DUMP_IDS=all \
    bash scripts/ls6_eval_val99.slurm || { echo "!! capeval_$arm failed"; rc=1; }
  for r in $(tr ',' ' ' < "$PAIR_IDS"); do
    [ -f "$out/structures/$r/coords.npz" ] || { echo "!! capeval_$arm: $r dump missing"; rc=1; }
  done
done

echo; echo "######## SCORING -- primary endpoint first"
for arm in $ARMS; do
  d="runs/eval_val99/capeval_$arm"
  [ -d "$d" ] || continue
  echo; echo "================ capeval_$arm"
  python3 -I scripts/analysis/displacement_vector_error.py --arm "capeval_$arm" \
    --pairs "$CAPEVAL_PAIRS" 2>&1 | tail -40 || { echo "!! disperr failed for $arm"; rc=1; }
  python3 -I scripts/score_state_rmsd.py "$d" --ids "$PAIR_IDS" 2>&1 | sed -n '2,40p'
  # CHEMISTRY, ON THE SAME DUMPS. The ladder and the displacement error can both be improved
  # by a model that stops producing molecules: on 7ciq/7dyn the displacement ranking of the
  # projection arms was the near-INVERSE of their chemical validity, and the best displacement
  # score in that set came from an arm whose phosphate was detached (21/100 intact).
  # An arm that improves displacement while losing validity is not a candidate.
  echo "---- chemistry (same dumps):"
  python3 -I scripts/check_chem_validity.py --dumps "$d" --ids "$PAIR_IDS" 2>&1 \
    | grep -E "^capeval|^arm " || { echo "!! chemistry check produced no row for $arm"; rc=1; }
  python3 -I scripts/check_residue_bonds.py "$(tr '\n' ',' < "$PAIR_IDS" | sed 's/,$//')" "$d" 2>&1 \
    | tail -1
done

echo; echo "######## done rc=$rc  $(date)"
exit $rc
