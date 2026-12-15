#!/bin/bash
#SBATCH -J mhc1-af3
#SBATCH -o logs/af3.%j.out
#SBATCH -e logs/af3.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 04:00:00
#SBATCH -A MCB26003
#
# AlphaFold 3 inference: the fourth arm of the cross-model benchmark.
#
# CAPACITY PROBE FIRST. Upstream characterises "up to 5,120 tokens on a single
# NVIDIA A100 80 GB". LS6 has A100 40 GB, which upstream does not characterise.
# Our complexes are ~380 tokens, far below that, but AF3_PROBE=1 (the default)
# runs exactly ONE record and stops, so a capacity failure costs one job and not
# a whole sweep. Set AF3_PROBE=0 for the full set once the probe has landed.
#
# NO GENETIC DATABASES. --run_data_pipeline=false skips MSA and template search,
# and the inputs are MSA-free by construction (af3_build_inputs.py sets both
# unpairedMsa and pairedMsa to ""), so the 252 GB / 630 GB databases are not
# fetched and --db_dir is not passed. If AF3 demands --db_dir even in this mode,
# the probe is where that surfaces.
set -euo pipefail
cd "$WORK/mhc1-boltz"

# NO cuda module. jax[cuda12] ships its own CUDA runtime as nvidia-*-cu12 wheels, and
# `module load cuda/12.8` puts the system CUDA ahead of them on LD_LIBRARY_PATH, after
# which jaxlib aborts with "The cuSPARSE library was not found" -- libcusparse.so.12 is
# present, just not where the system paths point (job 3681999 died exactly there). Only
# the driver (libcuda.so) has to come from the system, and that is always on the node.
module load gcc/13.2.0 python/3.12.11 hmmer/3.4
AF3_SRC="${AF3_SRC:-$WORK/src/alphafold3}"
ENV="${AF3_ENV:-$WORK/envs/af3}"

# Put every bundled nvidia wheel's lib dir first, in one place, so a new dependency does
# not have to be added by hand later.
NVLIB=$(find "$ENV/lib/python3.12/site-packages/nvidia" -maxdepth 2 -type d -name lib 2>/dev/null | sort | tr '\n' ':')
[ -n "$NVLIB" ] || { echo "!! no nvidia/*/lib dirs under $ENV -- jax[cuda12] is not installed"; exit 4; }
export LD_LIBRARY_PATH="${NVLIB}${LD_LIBRARY_PATH:-}"
export XLA_PYTHON_CLIENT_PREALLOCATE=false
WEIGHTS="${AF3_WEIGHTS:-$WORK/assets/af3}"
INPUTS="${AF3_INPUTS:-runs/af3/inputs}"
OUTROOT="${AF3_OUT:-runs/af3/preds}"
PROBE="${AF3_PROBE:-1}"

# model_dir must contain the weights and NOTHING else: params.select_model_files
# iterates every file in it and raises "Multiple models matched" on a second
# candidate. The sha256 and the download log live in $WORK/assets/af3_provenance.
n_in_dir=$(ls -1 "$WEIGHTS" | wc -l)
[ "$n_in_dir" -eq 1 ] || { echo "!! $WEIGHTS holds $n_in_dir files; AF3 wants only the weights"; ls -la "$WEIGHTS"; exit 3; }

mapfile -t JOBS < <(find "$INPUTS" -name '*.json' | sort)
[ "${#JOBS[@]}" -gt 0 ] || { echo "!! no job JSONs under $INPUTS -- run af3_build_inputs.py"; exit 3; }
echo "######## $(date)  ${#JOBS[@]} job files under $INPUTS"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
echo "weights: $(ls -la "$WEIGHTS" | tail -1)"

if [ "$PROBE" = "1" ]; then
  JOBS=("${JOBS[0]}")
  echo "######## PROBE MODE: one record only (${JOBS[0]}). AF3_PROBE=0 for the full set."
fi

mkdir -p "$OUTROOT"
fail=0
for j in "${JOBS[@]}"; do
  name=$(basename "$j" .json)
  fam=$(basename "$(dirname "$j")")
  out="$OUTROOT/$fam"
  mkdir -p "$out"
  # RESUME. A record that already has .cif output is skipped, so a run cut short by a
  # maintenance window or a time limit is resumed by resubmitting the same job rather than
  # repeating ~3.5 min of inference per finished record. AF3_FORCE=1 overrides.
  have=$(find "$out" -ipath "*${name}*" -name '*.cif' 2>/dev/null | wc -l)
  if [ "$have" -gt 0 ] && [ "${AF3_FORCE:-0}" != "1" ]; then
    echo "   $fam/$name already has $have cif -- skipping (AF3_FORCE=1 to redo)"
    continue
  fi
  echo; echo "######## $fam/$name  $(date +%T)"
  if "$ENV/bin/python" "$AF3_SRC/run_alphafold.py" \
        --json_path="$j" \
        --model_dir="$WEIGHTS" \
        --output_dir="$out" \
        --run_data_pipeline=false \
        --run_inference=true; then
    # Trust files, not exit codes: a model that writes nothing can still exit 0.
    n_cif=$(find "$out" -ipath "*${name}*" -name '*.cif' | wc -l)
    if [ "$n_cif" -eq 0 ]; then
      echo "!! $fam/$name produced NO .cif despite exiting 0"; fail=$((fail+1))
    else
      echo "   $fam/$name -> $n_cif cif"
    fi
  else
    echo "!! $fam/$name FAILED at inference"; fail=$((fail+1))
  fi
done

echo; echo "######## total .cif written: $(find "$OUTROOT" -name '*.cif' | wc -l), failures: $fail"
echo "######## done rc=$fail  $(date)"
exit "$fail"
