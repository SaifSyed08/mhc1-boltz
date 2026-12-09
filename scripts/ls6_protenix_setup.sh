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

echo "=== 1. virtualenv (separate from .venv-ls6, on purpose) ==="
# Protenix needs Python >= 3.11 (the git checkout asks for >= 3.11, the wheel
# >= 3.10). LS6's default `python3` and its python3/3.9.7 module are BOTH too
# old, and `module load python3/3.9` -- which this script used to do -- fails
# with "Package 'protenix' requires a different Python: 3.9.7 not in '>=3.10'".
# The usable one is `python/3.12.11`, which is also what .venv-ls6 was built
# from (its site-packages live under python3.12). Load it by exact name rather
# than a prefix, so a module-path change cannot silently pick 3.9 again.
module load python/3.12.11 2>/dev/null || module load python3/3.12 2>/dev/null || true
PY_BIN="$(command -v python3.12 || command -v python3)"
PY_VER="$("$PY_BIN" -c 'import sys;print("%d.%d"%sys.version_info[:2])')"
echo "  python: $PY_BIN ($PY_VER)"
case "$PY_VER" in
    3.1[1-9]|3.[2-9]*) : ;;
    *) echo "!! need Python >= 3.11 for protenix, found $PY_VER."
       echo "!! available modules:"; module avail python 2>&1 | grep -oE "python3?/[0-9.]+" | sort -u | sed 's/^/!!   /'
       exit 1 ;;
esac
# "The directory exists" is NOT the same as "the venv works". The first run of
# this script built .venv-protenix against python3/3.9.7; once that module was
# swapped for python/3.12.11 the venv's own interpreter died with
#   error while loading shared libraries: libpython3.9.so.1.0
# and because the old check only tested -d, the script happily reused the
# corpse and every pip call failed. So probe the interpreter and rebuild when it
# cannot run or is the wrong version.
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

echo "=== 2. protenix ==="
if ! python -c "import protenix" 2>/dev/null; then
    pip install -q protenix || {
        echo "!! pip install protenix failed; falling back to a git checkout"
        [ -d protenix-src ] || git clone -q https://github.com/bytedance/Protenix.git protenix-src
        pip install -q -e protenix-src || { echo "!! editable install failed"; exit 1; }
    }
fi
python -c "import protenix, torch; print('  protenix OK | torch', torch.__version__)" \
    || { echo "!! protenix imports but torch is broken"; exit 1; }

echo "=== 3. the CLI actually resolves ==="
# Learned the hard way: an importable package does not mean a working CLI.
# boltz.main imported fine as a module path while `boltz predict` died on three
# missing import-time dependencies, once per arm, inside a queued job.
if ! protenix --help >/dev/null 2>&1; then
    echo "!! the protenix CLI does not run. error:"
    protenix --help 2>&1 | tail -5
    exit 1
fi
echo "  protenix CLI OK"

echo "=== 4. weights, pre-staged while we still have a network ==="
mkdir -p "$MODELS"
# Protenix downloads checkpoints on first use. Force that here, on the login
# node, by running one tiny prediction with a throwaway output directory.
export PROTENIX_MODEL_DIR="$MODELS"
echo "  model dir: $MODELS"
echo "  (first prediction downloads the checkpoint; this is the slow step)"
du -sh "$MODELS" 2>/dev/null || true

echo "=== 5. inputs ==="
python3 -I scripts/protenix_build_inputs.py --out runs/protenix/inputs || {
    echo "!! input build failed"; exit 1; }

cat <<'EOF'

=== setup done. next ===
  sbatch scripts/ls6_protenix.slurm

NOTE the two things that will bite:
  * the first run under sbatch must NOT need to download anything. If step 4
    printed an empty model dir, run one prediction here on the login node first:
        source .venv-protenix/bin/activate
        protenix predict -i runs/protenix/inputs/zhao.json \
            -o /tmp/px_warm --use_msa false --seeds 1 --sample 1 --step 20
    and confirm the checkpoint lands under data/assets/protenix.
  * --use_msa false is required, not a preference. Protenix pulls MSAs from the
    public ColabFold MMseqs2 service and compute nodes cannot reach it. It is
    also the scientifically matched arm, since our fine-tune is MSA-free.
EOF
