#!/bin/bash
#SBATCH -J mhc1-px
#SBATCH -o logs/px.%j.out
#SBATCH -e logs/px.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -A CHE23010

# The first non-Boltz arm of the three-model benchmark Ernest asked for.
#
# Two models, both Apache-2.0, both needing no weights application:
#   protenix_base_default_v1.0.0    cutoff 2021-09-30  <- matched to Boltz-1/AF3
#   protenix_base_20250630_v1.0.0   cutoff 2025-06-30  <- deliberate LEAKAGE PROBE
#
# The second is not a mistake. Every structure in both families was deposited
# before 2021-09-30 (reports/RESULT_pretraining_cutoff.md), so the 2025 model has
# seen all of them and the matched model has seen them too -- but the 2025 model
# has also seen everything published since, including whatever later structures
# resolve these peptides. The gap between the two bounds what memorisation buys
# on exactly our records, for one extra flag.
#
# MSA-free throughout: compute nodes cannot reach the ColabFold MMseqs2 service
# Protenix uses, AND MSA-free is the matched regime for our fine-tune.
set -uo pipefail

REPO="$WORK/mhc1-boltz"
cd "$REPO" || exit 1
VENV="$REPO/.venv-protenix"
# shellcheck disable=SC1091
source "$REPO/scripts/ls6_env.sh" >/dev/null 2>&1 || true
source "$VENV/bin/activate" || { echo "!! no $VENV -- run scripts/ls6_protenix_setup.sh on a LOGIN node first"; exit 1; }
export PROTENIX_MODEL_DIR="$REPO/data/assets/protenix"
# torch resolves its CUDA extensions at import time and needs CUDA_HOME by name.
if [ -z "${CUDA_HOME:-}" ]; then
    _nvcc="$(command -v nvcc 2>/dev/null)"
    [ -n "$_nvcc" ] && CUDA_HOME="$(dirname "$(dirname "$_nvcc")")"
    [ -z "${CUDA_HOME:-}" ] && [ -d /opt/apps/cuda/12.8 ] && CUDA_HOME=/opt/apps/cuda/12.8
    export CUDA_HOME
fi
echo "CUDA_HOME=${CUDA_HOME:-UNSET}"

echo "=== preflight ==="
# Fail fast and once, rather than once per job inside the run loop.
if ! protenix pred --help >/dev/null 2>&1; then
    echo "!! protenix pred will not run:"; protenix pred --help 2>&1 | tail -6; exit 1
fi
for f in runs/protenix/inputs/zhao.json runs/protenix/inputs/epr.json; do
    [ -s "$f" ] || { echo "!! missing input $f -- run the setup script"; exit 1; }
done
if [ ! -d "$PROTENIX_MODEL_DIR" ] || [ -z "$(ls -A "$PROTENIX_MODEL_DIR" 2>/dev/null)" ]; then
    echo "!! $PROTENIX_MODEL_DIR is empty. Compute nodes have NO outbound"
    echo "!! network, so the checkpoint cannot be fetched here. Warm it on a"
    echo "!! login node first -- see the end of scripts/ls6_protenix_setup.sh."
    exit 1
fi
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
echo "  preflight OK"

SEEDS="${SEEDS:-1,2,3}"
NSAMPLE="${NSAMPLE:-5}"
NSTEP="${NSTEP:-200}"
MODELS="${MODELS:-protenix_base_default_v1.0.0 protenix_base_20250630_v1.0.0}"

rc_all=0
for model in $MODELS; do
  for fam in zhao epr; do
    out="runs/protenix/${model}/${fam}"
    if [ -d "$out" ] && [ -n "$(ls -A "$out" 2>/dev/null)" ]; then
        echo "--- $model/$fam already present, skipping"
        continue
    fi
    mkdir -p "$out"
    echo
    echo "=============================================================="
    echo " $model / $fam   seeds=$SEEDS samples=$NSAMPLE steps=$NSTEP"
    echo "=============================================================="
    protenix pred \
        -i "runs/protenix/inputs/${fam}.json" \
        -o "$out" \
        -n "$model" \
        --use_msa false \
        --seeds "$SEEDS" \
        --sample "$NSAMPLE" \
        --step "$NSTEP"
    rc=$?
    if [ $rc -ne 0 ]; then
        echo "!! $model/$fam failed rc=$rc"
        rc_all=1
    else
        echo "   $model/$fam done, $(find "$out" -name '*.cif' | wc -l) cif written"
    fi
  done
done

echo
echo "=============================================================="
echo " finished: $(date)   rc=$rc_all"
echo " score with: python3 -I scripts/protenix_score.py"
echo "=============================================================="
exit $rc_all
