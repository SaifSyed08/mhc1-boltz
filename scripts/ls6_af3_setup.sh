#!/usr/bin/env bash
# AlphaFold 3 setup on LS6. LOGIN NODE ONLY -- compute nodes have no outbound network.
#
# AF3 is the fourth arm of the cross-model benchmark. Inputs come from
# scripts/af3_build_inputs.py, converted from the SAME Protenix JSONs that Mol-1
# reuses, so all four models see byte-identical sequences, chain order and
# declared chemistry.
#
# ---------------------------------------------------------------------------
# WHY A NATIVE INSTALL AND NOT A CONTAINER. Checked on LS6 2026-12-15:
#   apptainer/singularity/docker/podman   -- none on PATH
#   module tacc-apptainer/1.4.1           -- AVAILABLE, so containers can RUN
#   max_user_namespaces = 0, /etc/subuid empty
#     -> `apptainer build --fakeroot` is NOT possible, and there is no Docker,
#        so the image CANNOT be built here. Upstream's Singularity recipe needs
#        `docker build` plus a local registry on a build machine first.
#   AF3 images may not be redistributed, so there is no public image to pull.
# Hence: build the .sif on a machine with Docker and copy it in, OR install
# natively, which is what this script does. Upstream calls the non-Docker path
# "not an officially supported mode" and documents it for CPU; it also states
# that a local non-Docker GPU install needs CUDA, cuDNN and JAX installed
# correctly, which is the configuration below. Treat GPU numbers from this
# install as needing a self-consistency check before they are quoted.
#
# WHAT WE DO NOT NEED. fetch_databases.sh pulls 252 GB compressed / 630 GB
# unzipped for genetic and template search. Our inputs are MSA-FREE by
# construction (af3_build_inputs.py sets BOTH unpairedMsa and pairedMsa to ""),
# and the data pipeline is skipped with --run_data_pipeline=false, so the
# databases are not fetched. Upstream does not explicitly confirm the DB
# directory is unnecessary in that mode -- ls6_af3.slurm therefore runs one
# record first and stops if it fails, rather than assuming.
#
# WEIGHTS. Fetched on 2026-12-15 straight from Google's own storage onto the
# login node, which is direct acquisition from Google, not redistribution:
#   https://storage.googleapis.com/alphafold3/af3.bin.zst
#   1020545840 bytes, sha256 in $WORK/assets/af3/af3.bin.zst.sha256, mode 0600.
# They may only be used if received directly from Google and MAY NOT be
# redistributed outside the receiving organisation, so this script still never
# copies or re-serves them -- it only checks they are in place.
# Outputs may not be used to train structure-prediction models, which forbids
# using AF3 predictions as fine-tuning targets for Boltz. Scoring AF3 against
# our crystals is unaffected.
# ---------------------------------------------------------------------------
set -euo pipefail
cd "$WORK/mhc1-boltz"

AF3_WEIGHTS="${AF3_WEIGHTS:-$WORK/assets/af3}"
AF3_SRC="${AF3_SRC:-$WORK/src/alphafold3}"
ENV="${AF3_ENV:-$WORK/envs/af3}"

# ---- 1. weights present, and named as upstream names them --------------------
if [ ! -d "$AF3_WEIGHTS" ]; then
  echo "!! $AF3_WEIGHTS does not exist."
  echo "!! Create it and place af3.bin (or af3.bin.zst) there. The parameters"
  echo "!! cannot be fetched by this script -- only the grant holder may move them."
  exit 3
fi
found=$(find "$AF3_WEIGHTS" -maxdepth 1 -name 'af3*.bin' -o -maxdepth 1 -name 'af3*.bin.zst' | head -1)
if [ -z "$found" ]; then
  echo "!! No af3*.bin or af3*.bin.zst in $AF3_WEIGHTS. Contents:"
  ls -la "$AF3_WEIGHTS" | sed 's/^/!!   /'
  exit 3
fi
echo "weights: $found ($(du -h "$found" | cut -f1))"
case "$found" in
  *.zst) echo "   NOTE: still compressed. Upstream does not state whether run_alphafold.py"
         echo "   reads .zst directly. If inference fails to load it, decompress in place"
         echo "   with: unzstd '$found'  (keeps the original)";;
esac

# ---- 2. toolchain ------------------------------------------------------------
# gcc/13.2.0, NOT the 9.4.0 default. AF3's native build compiles cifpp and abseil
# from source, and cifpp's utilities.hpp uses C++20 `requires` clauses: under gcc
# 9.4 the build reaches [185/221] and then dies with hundreds of
# "'requires' does not name a type". Concepts need gcc >= 10.
module load gcc/13.2.0 python/3.12.11 cuda/12.8 hmmer/3.4 2>/dev/null || {
  echo "!! module load failed; AF3 needs gcc>=10, python 3.12 and CUDA 12.x"; exit 4; }
export CC=gcc CXX=g++
echo "compiler: $(gcc --version | head -1)"
# The login node is cgroup-limited to 1 CPU with ulimit -u 300; uv's default
# rayon pool and parallel installs abort there with ThreadPoolBuildError.
export RAYON_NUM_THREADS=1 UV_CONCURRENT_DOWNLOADS=2 UV_CONCURRENT_BUILDS=1 \
       UV_CONCURRENT_INSTALLS=1 CMAKE_BUILD_PARALLEL_LEVEL=2
python3 --version
command -v uv >/dev/null 2>&1 || {
  echo "installing uv to \$HOME/.local/bin"
  curl -LsSf https://astral.sh/uv/install.sh | sh
  export PATH="$HOME/.local/bin:$PATH"; }
uv --version

# ---- 3. source ---------------------------------------------------------------
if [ ! -d "$AF3_SRC/.git" ]; then
  mkdir -p "$(dirname "$AF3_SRC")"
  git clone --depth 1 https://github.com/google-deepmind/alphafold3.git "$AF3_SRC"
else
  echo "$AF3_SRC already cloned; leaving it as is"
fi
cd "$AF3_SRC"
echo "alphafold3 at $(git rev-parse --short HEAD)"

# ---- 4. environment ----------------------------------------------------------
# uv sync builds the package; build_data writes the CCD/chemical-component data
# that inference needs (small, unrelated to the 252 GB genetic databases).
uv venv --python 3.12 "$ENV"
# UV_PROJECT_ENVIRONMENT, not VIRTUAL_ENV: `uv sync` manages the PROJECT env and
# would otherwise create ./.venv inside the clone and ignore $ENV entirely.
export UV_PROJECT_ENVIRONMENT="$ENV"
uv sync
uv pip install -q "jax[cuda12]"
uv run build_data
echo "env ready at $ENV"

# ---- 5. inputs ---------------------------------------------------------------
cd "$WORK/mhc1-boltz"
python3 -I scripts/af3_build_inputs.py --out runs/af3/inputs
echo
echo "NEXT: sbatch scripts/ls6_af3.slurm   (runs ONE record first as a smoke test)"
echo "CAUTION: upstream verified 5,120 tokens on an A100 *80 GB*. LS6 has A100 40 GB,"
echo "which upstream does not characterise. Our complexes are ~380 tokens / ~3.9k atoms,"
echo "far below that, but the first run is still treated as a capacity probe."
