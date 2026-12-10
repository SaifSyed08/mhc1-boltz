#!/bin/bash
# Mol-1 setup. LOGIN NODE ONLY -- compute nodes have no outbound network and
# this both pip-installs and downloads a 2.2 GB checkpoint.
#
# Mol-1 is the third arm of the benchmark Ernest asked for. Its input schema is
# IDENTICAL to Protenix's --
#     "modifications": [ { "ptmType": "CCD_SEP", "ptmPosition": 6 } ]
# -- verified against docs/infer_json_format.md in the upstream repo, which
# states ptmType is "a string containing CCD code of the modification" and
# ptmPosition is 1-based. So runs/protenix/inputs/*.json are reused verbatim and
# the two models see byte-identical inputs, which is the point of a benchmark.
#
# Every guard here exists because the Protenix setup failed five times in a row
# on exactly these things: wrong python module, a venv that existed but could
# not run, no CUDA_HOME, a preflight that checked the bare CLI instead of the
# subcommand, and a checkpoint check pointed at a directory the tool never uses.
set -uo pipefail

REPO="${WORK:-$HOME}/mhc1-boltz"
cd "$REPO" || { echo "!! no $REPO"; exit 1; }

if [ -n "${SLURM_JOB_ID:-}" ]; then
    echo "!! run this on a LOGIN node, not under sbatch: it needs the network."
    exit 1
fi

VENV="$REPO/.venv-mol1"
SRC="$REPO/third_party/Mol-1"
export MOL_ROOT_DIR="$REPO/data/assets/mol1"

echo "=== 1. environment ==="
# scripts/ls6_env.sh already loads cuda/12.8 and python/3.12.11. Use it rather
# than hand-rolling module loads, which is how the Protenix script ended up on
# python 3.9 and could not install anything.
# shellcheck disable=SC1091
source "$REPO/scripts/ls6_env.sh" >/dev/null 2>&1 || true
if [ -z "${CUDA_HOME:-}" ]; then
    _nvcc="$(command -v nvcc 2>/dev/null)"
    [ -n "$_nvcc" ] && CUDA_HOME="$(dirname "$(dirname "$_nvcc")")"
    [ -z "${CUDA_HOME:-}" ] && [ -d /opt/apps/cuda/12.8 ] && CUDA_HOME=/opt/apps/cuda/12.8
    export CUDA_HOME
fi
echo "  CUDA_HOME: ${CUDA_HOME:-UNSET}"
PY_BIN="$(command -v python3.12 || command -v python3)"
PY_VER="$("$PY_BIN" -c 'import sys;print("%d.%d"%sys.version_info[:2])')"
echo "  python:    $PY_BIN ($PY_VER)"
case "$PY_VER" in
    3.1[1-9]|3.[2-9]*) : ;;
    *) echo "!! need Python >= 3.11, found $PY_VER"; exit 1 ;;
esac

echo "=== 2. virtualenv ==="
# Probe the interpreter: a directory existing is not a working environment.
venv_ok=0
if [ -x "$VENV/bin/python" ]; then
    vv="$("$VENV/bin/python" -c 'import sys;print("%d.%d"%sys.version_info[:2])' 2>/dev/null)" || vv=""
    case "$vv" in
        3.1[1-9]|3.[2-9]*) venv_ok=1; echo "  reusing venv (python $vv)" ;;
        "") echo "  venv interpreter will not run; rebuilding" ;;
        *)  echo "  venv is python $vv, too old; rebuilding" ;;
    esac
fi
if [ "$venv_ok" -ne 1 ]; then
    rm -rf "$VENV"
    "$PY_BIN" -m venv "$VENV" || { echo "!! venv creation failed"; exit 1; }
fi
# shellcheck disable=SC1091
source "$VENV/bin/activate"
# $HOME is a 10 GB quota on LS6 and pip's download cache filled it during the
# Protenix install, after which sbatch refused every job with
# "filesystem /home1/... is over 98% allocated". Installing torch without this
# costs several GB of cache nobody reads again.
export PIP_NO_CACHE_DIR=1
python -m pip install -q --upgrade pip

echo "=== 3. Mol-1 source ==="
mkdir -p "$(dirname "$SRC")"
if [ ! -d "$SRC/.git" ]; then
    git clone --depth 1 https://github.com/molence/Mol-1.git "$SRC" || {
        echo "!! clone failed"; exit 1; }
else
    echo "  already cloned"
fi

echo "=== 4. install ==="
if ! python -c "import mol" 2>/dev/null; then
    # LS6 runs CUDA 12.8. Upstream says to use the cuda12 extra for any driver
    # older than CUDA 13.0, so cuda12 is correct here and plain [cuda] is not.
    ( cd "$SRC" && pip install -e ".[cuda12]" ) || {
        echo "!! pip install -e .[cuda12] failed"; exit 1; }
fi
python -c "import mol; print('  mol imported')" || { echo "!! import mol failed"; exit 1; }
python -c "import torch; print('  torch', torch.__version__)" || true

echo "=== 5. the SUBCOMMAND resolves ==="
# Check `mol pred`, not bare `mol`: `protenix --help` passed happily while the
# subcommand name was wrong, and the job only failed after it had a GPU.
if ! mol pred --help >/dev/null 2>&1; then
    echo "!! 'mol pred' does not run:"; mol pred --help 2>&1 | tail -8; exit 1
fi
echo "  mol pred OK"

echo "=== 6. checkpoint (2.2 GB), staged here because compute nodes have no network ==="
mkdir -p "$MOL_ROOT_DIR/checkpoint"
CKPT="$MOL_ROOT_DIR/checkpoint/mol-1-base.pt"
if [ -s "$CKPT" ]; then
    echo "  have mol-1-base.pt ($(du -h "$CKPT" | cut -f1))"
else
    curl -L --fail --retry 3 --continue-at - \
        -o "$CKPT" \
        "https://mol-1-release.oss-cn-shanghai.aliyuncs.com/checkpoint/mol-1-base.pt" || {
        echo "!! checkpoint download failed"; rm -f "$CKPT"; exit 1; }
    echo "  got mol-1-base.pt ($(du -h "$CKPT" | cut -f1))"
fi

echo "=== 7. inputs (shared with Protenix, byte-identical) ==="
for f in runs/protenix/inputs/zhao.json runs/protenix/inputs/epr.json; do
    if [ -s "$f" ]; then echo "  have $f"
    else echo "  building..."; python3 -I scripts/protenix_build_inputs.py --out runs/protenix/inputs || exit 1; fi
done

cat <<EOF

=== setup done ===
  sbatch scripts/ls6_mol1.slurm

MOL_ROOT_DIR=$MOL_ROOT_DIR
--use_msa false is REQUIRED, not a preference: Mol-1 pulls MSAs from the public
ColabFold MMseqs2 service and compute nodes cannot reach it. It is also the
scientifically matched arm, since our fine-tune is MSA-free.
EOF
