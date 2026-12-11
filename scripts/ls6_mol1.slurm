#!/bin/bash
#SBATCH -J mhc1-mol1
#SBATCH -o logs/mol1.%j.out
#SBATCH -e logs/mol1.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -A MCB26003                    # Kozakov group startup -- the ONLY allocation on this account
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

# Mol-1: third arm of the three-model benchmark.
#
# Runs the SAME input JSONs as the Protenix job (runs/protenix/inputs/*.json),
# because Mol-1's modification schema is identical -- ptmType/ptmPosition with a
# CCD code -- so the two models see byte-identical inputs. Any difference in
# output is architecture and weights, not input handling.
#
# Each record appears twice, as a "mod" arm with the chemistry declared and a
# "nomod" arm with the identical sequence and no modifications. For the three
# unmodified records (7CIQ, 7RZD, 7S8F) the two arms are literally the same
# input, which gives a free sampler-noise yardstick to measure every real
# mod-vs-nomod difference against.
set -uo pipefail

REPO="$WORK/mhc1-boltz"
cd "$REPO" || exit 1
VENV="$REPO/.venv-mol1"
# shellcheck disable=SC1091
source "$REPO/scripts/ls6_env.sh" >/dev/null 2>&1 || true
# Mol-1's bundled Fast LayerNorm CUDA extension does not build for sm80 under
# torch 2.10.0+cu128, and the failure is at MODEL CONSTRUCTION, long before any
# input is read -- jobs 3661087 and 3661353 both died there in ~3 minutes with
# "Unable to load or build the Fast LayerNorm CUDA extension for sm80". The
# error names its own fix.
export LAYERNORM_TYPE=torch

source "$VENV/bin/activate" || { echo "!! no $VENV -- run scripts/ls6_mol1_setup.sh on a LOGIN node first"; exit 1; }
export MOL_ROOT_DIR="$REPO/data/assets/mol1"
if [ -z "${CUDA_HOME:-}" ]; then
    _nvcc="$(command -v nvcc 2>/dev/null)"
    [ -n "$_nvcc" ] && CUDA_HOME="$(dirname "$(dirname "$_nvcc")")"
    [ -z "${CUDA_HOME:-}" ] && [ -d /opt/apps/cuda/12.8 ] && CUDA_HOME=/opt/apps/cuda/12.8
    export CUDA_HOME
fi
echo "CUDA_HOME=${CUDA_HOME:-UNSET}  MOL_ROOT_DIR=$MOL_ROOT_DIR"

SEEDS="${SEEDS:-1,2,3}"
NSAMPLE="${NSAMPLE:-5}"
NSTEP="${NSTEP:-200}"

# MSA arm. Mol-1 reads the same input JSONs as Protenix, so the _msa variants
# written by scripts/protenix_inject_msa.py work here unchanged. Defaults keep
# the MSA-free behaviour, and the MSA arm writes to its own OUT_TAG so the
# MSA-free results stay intact as their own arm.
FAMS="${FAMS:-zhao epr}"
USE_MSA="${USE_MSA:-false}"
INPUT_SUFFIX="${INPUT_SUFFIX:-}"
OUT_TAG="${OUT_TAG:-}"
echo "FAMS=$FAMS use_msa=$USE_MSA input_suffix=${INPUT_SUFFIX:-none} out_tag=${OUT_TAG:-none}"

echo "=== preflight ==="
# Check the subcommand, the inputs and the exact checkpoint file. Fail once,
# here, rather than once per arm after the GPU is already allocated.
if ! mol pred --help >/dev/null 2>&1; then
    echo "!! 'mol pred' will not run:"; mol pred --help 2>&1 | tail -8; exit 1
fi
for fam in $FAMS; do
    f="runs/protenix/inputs/${fam}${INPUT_SUFFIX}.json"
    [ -s "$f" ] || { echo "!! missing input $f -- run scripts/ls6_mol1_setup.sh"; exit 1; }
done
CKPT="$MOL_ROOT_DIR/checkpoint/mol-1-base.pt"
if [ ! -s "$CKPT" ]; then
    echo "!! missing $CKPT"
    echo "!! Compute nodes have NO outbound network, so this cannot be fetched"
    echo "!! here. Stage it on a LOGIN node: bash scripts/ls6_mol1_setup.sh"
    exit 1
fi
echo "  checkpoint OK ($(du -h "$CKPT" | cut -f1))"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true
echo "  preflight OK"

rc_all=0
for fam in $FAMS; do
    out="runs/mol1/${fam}${OUT_TAG}"
    # Count STRUCTURES, do not test whether the directory is non-empty. A
    # failed run writes per-sample reports into $out/ERR, which made the
    # directory non-empty and so made the next run skip it -- turning one
    # failure into a permanent, silent one. Job 3666001 skipped the epr family
    # on nothing but 8 ERR files left by 3665228.
    have=$(find "$out" -name '*.cif' 2>/dev/null | wc -l | tr -d ' ')
    if [ "${have:-0}" -gt 0 ]; then
        echo "=== $fam: $have structure(s) already there, skipping ==="
        continue
    fi
    mkdir -p "$out"
    echo "=== $fam ==="
    # --use_msa false is REQUIRED: MSAs come from the public ColabFold MMseqs2
    # service and this node has no route to it. It is also the matched regime.
    mol pred \
        -i "runs/protenix/inputs/${fam}${INPUT_SUFFIX}.json" \
        -o "$out" \
        --use_msa "$USE_MSA" \
        --use_template false \
        -s "$SEEDS" \
        -e "$NSAMPLE" \
        -p "$NSTEP"
    rc=$?
    echo "  $fam rc=$rc  structures=$(find "$out" -name '*.cif' 2>/dev/null | wc -l)"
    [ "$rc" -ne 0 ] && rc_all=$rc
done

echo "=== done, rc=$rc_all ==="
echo "total structures: $(find runs/mol1 -name '*.cif' 2>/dev/null | wc -l)"
exit "$rc_all"
