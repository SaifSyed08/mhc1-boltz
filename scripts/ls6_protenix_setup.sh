#!/bin/bash
# Login-node setup for the Protenix cross-model arm. RUN ON A LOGIN NODE.
#
# Compute nodes on LS6 have no outbound network, so everything that touches the
# internet happens here: the pip install and the model weights. This is the same
# constraint that cost a queue slot when ccd.pkl was missing, and again when the
# boltz predict CLI turned out to have no click/requests/biopython.
#
# A SEPARATE VIRTUALENV, deliberately. Protenix pins its own torch and numpy.
# .venv-ls6 holds a working Boltz training stack (torch 2.11.0+cu128, numpy
# 2.5.3) that two running jobs depend on and that took real effort to get right;
# installing a second structure predictor into it is how you lose it. Nothing
# here touches .venv-ls6.
set -uo pipefail

REPO="${WORK}/mhc1-boltz"
cd "$REPO" || { echo "!! no $REPO"; exit 1; }

if [ -n "${SLURM_JOB_ID:-}" ]; then
    echo "!! this is the SETUP script and it needs the network."
    echo "!! run it on a login node, not under sbatch."
    exit 1
fi

VENV="$REPO/.venv-protenix"
MODELS="$REPO/data/assets/protenix"

echo "=== 1. environment ==="
# USE THE REPO'S OWN ENV SCRIPT. scripts/ls6_env.sh already loads cuda/12.8 and
# python/3.12.11, which is exactly what is needed here, and I had reimplemented
# both by hand and got them wrong twice: first `module load python3/3.9`, which
# cannot install protenix at all, and then no CUDA at all, which makes the
# protenix CLI die on "CUDA_HOME environment variable is not set" because torch
# resolves its CUDA extensions at import time.
# shellcheck disable=SC1091
source "$REPO/scripts/ls6_env.sh" >/dev/null 2>&1 || true

# CUDA_HOME is not exported by the module, and torch.utils.cpp_extension needs
# it by name. Derive it from nvcc so it tracks whichever cuda module loaded.
if [ -z "${CUDA_HOME:-}" ]; then
    _nvcc="$(command -v nvcc 2>/dev/null)"
    if [ -n "$_nvcc" ]; then
        CUDA_HOME="$(dirname "$(dirname "$_nvcc")")"
    elif [ -d /opt/apps/cuda/12.8 ]; then
        CUDA_HOME=/opt/apps/cuda/12.8
    fi
    export CUDA_HOME
fi
echo "  CUDA_HOME: ${CUDA_HOME:-UNSET}"

PY_BIN="$(command -v python3.12 || command -v python3)"
PY_VER="$("$PY_BIN" -c 'import sys;print("%d.%d"%sys.version_info[:2])')"
echo "  python:    $PY_BIN ($PY_VER)"
case "$PY_VER" in
    3.1[1-9]|3.[2-9]*) : ;;
    *) echo "!! need Python >= 3.11 for protenix, found $PY_VER."
       module avail python 2>&1 | grep -oE "python3?/[0-9.]+" | sort -u | sed 's/^/!!   /'
       exit 1 ;;
esac

echo "=== 2. virtualenv (separate from .venv-ls6, on purpose) ==="
# "The directory exists" is NOT the same as "the venv works": the first run
# built this against python 3.9, and once the module changed its own interpreter
# died with "error while loading shared libraries: libpython3.9.so.1.0" while a
# -d test still passed. Probe the interpreter and rebuild if it is broken.
venv_ok=0
if [ -x "$VENV/bin/python" ]; then
    vv="$("$VENV/bin/python" -c 'import sys;print("%d.%d"%sys.version_info[:2])' 2>/dev/null)" || vv=""
    case "$vv" in
        3.1[1-9]|3.[2-9]*) venv_ok=1; echo "  reusing existing venv (python $vv)" ;;
        "") echo "  existing venv's interpreter will not run; rebuilding" ;;
        *)  echo "  existing venv is python $vv, too old; rebuilding" ;;
    esac
fi
if [ "$venv_ok" -ne 1 ]; then
    rm -rf "$VENV"
    "$PY_BIN" -m venv "$VENV" || { echo "!! venv creation failed"; exit 1; }
    echo "  created $VENV on python $PY_VER"
fi
# shellcheck disable=SC1091
source "$VENV/bin/activate"
python -m pip install -q --upgrade pip

echo "=== 3. protenix ==="
if ! python -c "import protenix" 2>/dev/null; then
    pip install -q protenix || {
        echo "!! pip install protenix failed; falling back to a git checkout"
        [ -d protenix-src ] || git clone -q https://github.com/bytedance/Protenix.git protenix-src
        pip install -q -e protenix-src || { echo "!! editable install failed"; exit 1; }
    }
fi
python -c "import protenix, torch; print('  protenix OK | torch', torch.__version__)" \
    || { echo "!! protenix imports but torch is broken"; exit 1; }

echo "=== 4. the CLI actually resolves ==="
# Learned the hard way: an importable package does not mean a working CLI.
# boltz.main imported fine as a module path while `boltz predict` died on three
# missing import-time dependencies, once per arm, inside a queued job.
# Check the SUBCOMMAND, not just the CLI: `protenix --help` succeeds even
# when the subcommand name is wrong, which is how I shipped `protenix predict`
# (the command is `pred`) through a setup that reported "CLI OK".
if ! protenix pred --help >/dev/null 2>&1; then
    echo "!! `protenix pred` does not run. error:"
    protenix pred --help 2>&1 | tail -6
    exit 1
fi
echo "  protenix pred OK"

echo "=== 5. weights, pre-staged while we still have a network ==="
# Protenix downloads checkpoints on first use and caches them in
# $HOME/checkpoint, NOT anywhere we can point it at: PROTENIX_MODEL_DIR has no
# effect, which this script used to assume it did. Compute nodes have no
# outbound network, so every checkpoint must be pulled HERE, on the login node,
# by running one tiny prediction per model.
# Protenix hardcodes $HOME/checkpoint and ignores PROTENIX_MODEL_DIR. $HOME on
# LS6 is a 10 GB quota, and two checkpoints at 1.48 GB each, plus pip's download
# cache from installing torch, filled it to 100% and made sbatch refuse EVERY
# new job with "filesystem /home1/... is over 98% allocated". So point
# $HOME/checkpoint at $WORK (1 TB) with a symlink before anything downloads.
CKPT_REAL="$REPO/data/assets/protenix_ckpt"
CKPT_DIR="$HOME/checkpoint"
mkdir -p "$CKPT_REAL"
if [ -e "$CKPT_DIR" ] && [ ! -L "$CKPT_DIR" ]; then
    mv "$CKPT_DIR"/*.pt "$CKPT_REAL"/ 2>/dev/null || true
    rmdir "$CKPT_DIR" 2>/dev/null || rm -rf "$CKPT_DIR"
fi
[ -L "$CKPT_DIR" ] || ln -s "$CKPT_REAL" "$CKPT_DIR"
# pip's cache is the other half of the problem and is pure cache.
export PIP_NO_CACHE_DIR=1
echo "  cache: $CKPT_DIR -> $CKPT_REAL"
for model in protenix_base_default_v1.0.0 protenix_base_20250630_v1.0.0; do
    if [ -s "$CKPT_DIR/${model}.pt" ]; then
        echo "  have ${model}.pt ($(du -h "$CKPT_DIR/${model}.pt" | cut -f1))"
        continue
    fi
    echo "  fetching ${model} (slow: ~1.5 GB)"
    # Login nodes cap memory, so this tiny run may OOM in post-processing AFTER
    # the download. That is fine -- we only need the .pt on disk.
    protenix pred -i runs/protenix/inputs/zhao.json -o "$(mktemp -d)" \
        -n "$model" --use_msa false -s 1 -e 1 -p 20 >/dev/null 2>&1 || true
    if [ -s "$CKPT_DIR/${model}.pt" ]; then
        echo "  got ${model}.pt ($(du -h "$CKPT_DIR/${model}.pt" | cut -f1))"
    else
        echo "  !! ${model}.pt did NOT land; the slurm preflight will reject this arm"
    fi
done

echo "=== 6. inputs ==="
python3 -I scripts/protenix_build_inputs.py --out runs/protenix/inputs || {
    echo "!! input build failed"; exit 1; }

cat <<'EOF'

=== setup done. next ===
  sbatch scripts/ls6_protenix.slurm

NOTE the two things that will bite:
  * the first run under sbatch must NOT need to download anything. If step 4
    printed an empty model dir, run one prediction here on the login node first:
        source .venv-protenix/bin/activate
        protenix pred -i runs/protenix/inputs/zhao.json \
            -o /tmp/px_warm --use_msa false --seeds 1 --sample 1 --step 20
    and confirm the checkpoint lands under data/assets/protenix.
  * --use_msa false is required, not a preference. Protenix pulls MSAs from the
    public ColabFold MMseqs2 service and compute nodes cannot reach it. It is
    also the scientifically matched arm, since our fine-tune is MSA-free.
EOF
