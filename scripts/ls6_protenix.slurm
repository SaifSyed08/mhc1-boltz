#!/bin/bash
#SBATCH -J mhc1-px
#SBATCH -o logs/px.%j.out
#SBATCH -e logs/px.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -A MCB26003                    # Kozakov group startup allocation -- the ONLY one on this account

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
# Protenix IGNORES PROTENIX_MODEL_DIR and caches checkpoints in $HOME/checkpoint
# (verified empirically: the warm-up left protenix_base_default_v1.0.0.pt there,
# 1.48 GB, while the dir this used to point at stayed empty). Keeping the old
# variable here would have made the preflight below check a path that is always
# empty and reject a perfectly good run. $HOME is shared with the compute nodes,
# so a login-node warm-up is visible here.
CKPT_DIR="${PROTENIX_CKPT_DIR:-$HOME/checkpoint}"
# torch resolves its CUDA extensions at import time and needs CUDA_HOME by name.
if [ -z "${CUDA_HOME:-}" ]; then
    _nvcc="$(command -v nvcc 2>/dev/null)"
    [ -n "$_nvcc" ] && CUDA_HOME="$(dirname "$(dirname "$_nvcc")")"
    [ -z "${CUDA_HOME:-}" ] && [ -d /opt/apps/cuda/12.8 ] && CUDA_HOME=/opt/apps/cuda/12.8
    export CUDA_HOME
fi
echo "CUDA_HOME=${CUDA_HOME:-UNSET}"

MODELS="${MODELS:-protenix_base_default_v1.0.0 protenix_base_20250630_v1.0.0}"

# MSA arm. The MSA-free results already on disk stay valid as their own arm;
# this must not overwrite them, so an MSA run gets its own OUT_TAG. Defaults
# reproduce the MSA-free behaviour exactly.
FAMS="${FAMS:-zhao epr}"
USE_MSA="${USE_MSA:-false}"
INPUT_SUFFIX="${INPUT_SUFFIX:-}"
OUT_TAG="${OUT_TAG:-}"
echo "FAMS=$FAMS use_msa=$USE_MSA input_suffix=${INPUT_SUFFIX:-none} out_tag=${OUT_TAG:-none}"

echo "=== preflight ==="
# Fail fast and once, rather than once per job inside the run loop.
if ! protenix pred --help >/dev/null 2>&1; then
    echo "!! protenix pred will not run:"; protenix pred --help 2>&1 | tail -6; exit 1
fi
for fam in $FAMS; do
    f="runs/protenix/inputs/${fam}${INPUT_SUFFIX}.json"
    [ -s "$f" ] || { echo "!! missing input $f -- run the setup script"; exit 1; }
done

# USE_MSA DEFAULTS TO false, AND THAT DEFAULT OVERRIDES THE MSA PATHS CARRIED
# INSIDE THE INPUT JSON. Jobs 3673150/3673152/3673153 (2026-12-12) all ran
# single-sequence -- N_msa 1 against the published run's 12424 -- and had to be
# cancelled and their output marked DO_NOT_USE, because
# reports/RESULT_protenix_msafree_fails.md records that single-sequence Protenix
# cannot fold MHC-I at all (alpha1/alpha2 15-18 A out). The inputs named their
# alignments; the flag ignored them; nothing complained.
#
# An input that went to the trouble of naming an alignment and a run that
# declines to use it are almost never both intended, so say so and stop rather
# than burn an hour proving it again. USE_MSA=false is still reachable
# deliberately -- it just has to be said twice.
for fam in $FAMS; do
    f="runs/protenix/inputs/${fam}${INPUT_SUFFIX}.json"
    if grep -q 'MsaPath' "$f" && [ "$USE_MSA" != "true" ]; then
        echo "!! $f names MSA files but USE_MSA=$USE_MSA, which overrides them."
        echo "!! Every structure would be folded single-sequence. See"
        echo "!!   reports/RESULT_protenix_msafree_fails.md"
        echo "!! Pass USE_MSA=true, or PROTENIX_ALLOW_NO_MSA=1 if you really mean"
        echo "!! to run single-sequence on an input that carries alignments."
        [ "${PROTENIX_ALLOW_NO_MSA:-}" = "1" ] || exit 1
        echo "!! PROTENIX_ALLOW_NO_MSA=1 set -- proceeding single-sequence."
    fi
done
echo "  use_msa=$USE_MSA consistent with the inputs"
# Check the EXACT checkpoint each arm will load, not merely that some directory
# is non-empty. Compute nodes have no outbound network, so a checkpoint that is
# missing here cannot be fetched and the arm would die after queueing.
for model in ${MODELS:-protenix_base_default_v1.0.0 protenix_base_20250630_v1.0.0}; do
    if [ ! -s "$CKPT_DIR/${model}.pt" ]; then
        echo "!! missing $CKPT_DIR/${model}.pt"
        echo "!! Compute nodes have NO outbound network, so this cannot be"
        echo "!! fetched here. Warm it on a LOGIN node first:"
        echo "!!   bash scripts/ls6_protenix_setup.sh"
        echo "!! present in $CKPT_DIR:"; ls -1 "$CKPT_DIR" 2>/dev/null | sed 's/^/!!   /'
        exit 1
    fi
    echo "  checkpoint OK: ${model}.pt ($(du -h "$CKPT_DIR/${model}.pt" | cut -f1))"
done
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
echo "  preflight OK"

SEEDS="${SEEDS:-1,2,3}"
NSAMPLE="${NSAMPLE:-5}"
NSTEP="${NSTEP:-200}"

rc_all=0
for model in $MODELS; do
  for fam in $FAMS; do
    out="runs/protenix/${model}/${fam}${OUT_TAG}"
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
        -i "runs/protenix/inputs/${fam}${INPUT_SUFFIX}.json" \
        -o "$out" \
        -n "$model" \
        --use_msa "$USE_MSA" \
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
