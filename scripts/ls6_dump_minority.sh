#!/bin/bash
# Dump coordinates for the minority-MHC-cluster validation records.
#
# Why: reports/RESULT_dataset_structure.md shows 96.5% of training records sit in
# one MHC sequence cluster (2yez_0). Grouping by the longest VALID protein chain,
# only three validation records fall outside it:
#
#   7rtd, 7rtr   cluster 6avg_3   11 training records
#   8d5q         cluster 1tmc_0   20 training records
#
# (7phr looks like a fourth but is not: its longest chain is an invalid 356-mer,
# while its valid MHC chain is 2yez_0. Included below only as a control.)
#
# 7RTD and 7RTR are the useful pair. Same peptide cluster (7n6e_2, 9 residues),
# same MHC cluster, and IDENTICAL model input -- both present three valid chains
# of 365 + 100 + 9. They differ only in a TCR that is deposited in 7RTR
# (203 + 241 residues, valid=false) and never reaches the model. That is exactly
# the KRAS setup from RESULT_basin_collapse.md, but in a groove the model saw 11
# times instead of 882.
#
# The accuracy half of this comparison is already done from the metrics alone and
# went AGAINST the training-frequency hypothesis: minority records score better,
# not worse (0.481 vs 0.820 median on pretrained). What is missing is the
# conformer half -- whether predictions for 7RTD/7RTR collapse onto one deposited
# structure the way the KRAS families do. That needs coordinates, hence this job.
#
# Submit from the repo root on LS6:
#   bash scripts/ls6_dump_minority.sh
#
# Note the partition: gpu-a100-dev caps at 2 h and job 3638260 died on that limit
# running this same eval, so this uses gpu-a100 with 4 h.

set -uo pipefail
cd "${WORK:?WORK unset}/mhc1-boltz" || exit 1

# Space-separated, NOT commas: sbatch --export splits its own argument on
# commas, so only the first id would reach the job (src/structure_dump.py:56-59).
IDS="7rtd 7rtr 8d5q 7phr"

# Two checkpoints: the pretrained baseline and the best fine-tune on record
# (conf_abrupt1b, 0.685 top-1 median). Edit CKPTS to change.
CKPTS="pre_min:data/assets/boltz1_conf.ckpt"
if [ -f runs/ls6_msa_abrupt/last.ckpt ]; then
    CKPTS="$CKPTS ft_min:runs/ls6_msa_abrupt/last.ckpt"
else
    echo "note: runs/ls6_msa_abrupt/last.ckpt not found; submitting pretrained only."
    echo "      pass CKPTS=\"name:path ...\" to override."
fi
[ -n "${CKPTS_OVERRIDE:-}" ] && CKPTS="$CKPTS_OVERRIDE"

echo "checkpoints: $CKPTS"
echo "dump ids:    $IDS"

sbatch -p gpu-a100 -t 04:00:00 \
    -J mhc1-dump-min \
    -o logs/dumpmin.%j.out -e logs/dumpmin.%j.err \
    --export=ALL,EVAL_CKPTS="$CKPTS",STRUCTURE_DUMP_IDS="$IDS" \
    scripts/ls6_eval_val99.slurm

echo
echo "When it finishes, pull with:"
echo "  rsync -av --include='*/' --include='structures/***' --include='*.jsonl' \\"
echo "    --exclude='*' ls6:\$WORK/mhc1-boltz/runs/eval_val99/ ~/work/ls6-pull/eval_minority/"
echo "Then:"
echo "  python scripts/basin_collapse.py --ckpt pre_min --pull-root ~/work/ls6-pull/eval_minority"
