#!/bin/bash
# Stage the MSA-free Protenix arm. RUN ON A LOGIN NODE -- compute nodes have no
# outbound network.
#
# WHY A DIFFERENT CHECKPOINT. Job 3660583 ran protenix_base_default_v1.0.0 and
# protenix_base_20250630_v1.0.0 with --use_msa false and produced 480 structures
# at 15-18 A groove fit, none usable. Those base checkpoints default to MSA ON
# (batch_inference.py:837-843); upstream warns at msa_search.py:243 that running
# them without MSA and without an ESM substitute "might degrade performance
# significantly", and it does. See reports/RESULT_protenix_msafree_fails.md.
#
# protenix_mini_esm_v0.5.0 is one of only two checkpoints for which upstream's
# own default-params block sets use_msa = False (batch_inference.py:846-857). It
# substitutes an ESM-2 language-model embedding for the MSA, so single-sequence
# is its designed regime rather than a deprivation.
#
# WHAT IT COSTS. It is a *mini* model at cycle=4/step=5, version 0.5.0. It is
# neither cutoff-matched to Boltz-1 nor capacity-matched, so it CANNOT separate
# "architecture" from "data access". It can answer the question topic-3
# question 1 actually asks: does a non-Boltz model read phosphorylation.
#
# Usage:
#   bash scripts/ls6_protenix_miniesm_setup.sh
#   MODELS=protenix_mini_esm_v0.5.0 NSTEP=5 sbatch scripts/ls6_protenix.slurm
#
# NSTEP=5 IS NOT OPTIONAL. Our slurm defaults NSTEP to 200, which is the base
# models' budget. Forcing 200 onto a model trained at 5 is the same class of
# mistake as running a base model without its MSA.
set -uo pipefail

cd "$WORK/mhc1-boltz" || { echo "!! no \$WORK/mhc1-boltz"; exit 1; }

B=https://protenix.tos-cn-beijing.volces.com/checkpoint
D=$(readlink -f "$HOME/checkpoint")
if [ -z "$D" ] || [ ! -d "$D" ]; then
    echo "!! \$HOME/checkpoint does not resolve to a directory."
    echo "!! It must be a SYMLINK into \$WORK: these weights are ~5.9 GB and"
    echo "!! \$HOME has a 10 GB quota. Over 98% there, sbatch refuses EVERY job."
    exit 1
fi
case "$D" in
  /work/*) : ;;
  *) echo "!! \$HOME/checkpoint resolves to $D, which is not under /work."
     echo "!! Refusing: 5.9 GB into \$HOME would break job submission."; exit 1 ;;
esac
echo "checkpoints -> $D"

for f in protenix_mini_esm_v0.5.0.pt \
         esm2_t36_3B_UR50D.pt \
         esm2_t36_3B_UR50D-contact-regression.pt; do
    if [ -s "$D/$f" ]; then
        echo "  have $f ($(du -h "$D/$f" | cut -f1))"; continue
    fi
    echo "  fetching $f ..."
    # -c so a dropped transfer resumes; the 5.3 GB file comes from a Beijing
    # bucket and took ~40 minutes from Texas.
    wget -q --show-progress -c -O "$D/$f.part" "$B/$f" \
        && mv "$D/$f.part" "$D/$f" \
        || { echo "  !! failed $f"; rm -f "$D/$f.part"; }
done

# ESM weight lookup has TWO resolutions in this package and they disagree:
#   compute_esm.py:49          local_esm_dir="release_data/checkpoint"  (CWD-relative)
#   colab_request_parser.py:47 $PROTENIX_ROOT_DIR/checkpoint            ($HOME by default)
# Rather than trace which one the inference path reaches, satisfy both.
mkdir -p release_data
ln -sfn "$D" release_data/checkpoint
echo "release_data/checkpoint -> $(readlink -f release_data/checkpoint)"

echo "=== staged ==="
ls -lh "$D" | grep -E "mini_esm|esm2" | awk '{print "  ", $5, $9}'
echo "=== \$HOME usage (must stay well under 10 GB) ==="
du -sh "$HOME" 2>/dev/null

miss=0
for f in protenix_mini_esm_v0.5.0.pt esm2_t36_3B_UR50D.pt; do
    [ -s "$D/$f" ] || { echo "!! still missing $f"; miss=1; }
done
[ "$miss" -eq 0 ] && echo "ready: MODELS=protenix_mini_esm_v0.5.0 NSTEP=5 sbatch scripts/ls6_protenix.slurm"
exit "$miss"
