#!/bin/bash
#----------------------------------------------------------------------------
# Validation only, on all 99 validation-era records, for each checkpoint below,
# through the same launch path as training (scripts/ls6_unfrozen.slurm with
# CONFIG/RUN_DIR/EXTRA_ARGS), so the numbers line up with training-time
# validations. Per checkpoint, runs/eval_val99/<name>/ gets val_state.json and
# val_peptide_rank*.jsonl -- per-structure MHC-peptide CA RMSD, the metric
# MHC-Fine is judged on, which no run here has measured before.
#
# Why 99 and not subset30: the 69 records outside subset30 were never trained
# on and never used to pick a checkpoint (configs/mhc1_eval_ls6_val99.yaml).
#
# ~20 min per checkpoint on 3 GPUs. A checkpoint whose directory already has a
# finished validation is skipped, so a resubmission only does what is missing.
#----------------------------------------------------------------------------

#SBATCH -J mhc1-eval99
#SBATCH -o logs/eval99.%j.out
#SBATCH -e logs/eval99.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
# EVAL_CONFIG picks a different eval config, for arms that differ in something
# a command-line override cannot reach. train.py:110 merges overrides with a
# plain OmegaConf.merge and no hydra grammar, so a LIST element -- such as
# data.datasets[0].target_dir -- cannot be addressed from EVAL_EXTRA at all: the
# dotlist key `datasets.0` becomes a DictConfig and the merge raises
# "Cannot merge DictConfig with ListConfig". Jobs 3667759-61 all died that way.
export CONFIG="${EVAL_CONFIG:-../configs/mhc1_eval_ls6_val99.yaml}"
echo "   CONFIG=$CONFIG"

CKPTS=(
  "pretrained:$REPO/data/assets/boltz1_conf.ckpt"
  "step153:$REPO/runs/ls6_unfrozen/r3_end_step153.ckpt"
)
# Other checkpoints: EVAL_CKPTS="name:path name:path" (paths relative to the repo
# or absolute), e.g. sbatch --export=ALL,EVAL_CKPTS="b9_3e-4_last:runs/ls6_b9_lr3e-4/last.ckpt" ...
if [ -n "${EVAL_CKPTS:-}" ]; then
    read -r -a CKPTS <<< "$EVAL_CKPTS"
    for i in "${!CKPTS[@]}"; do
        n=${CKPTS[$i]%%:*}; p=${CKPTS[$i]#*:}
        case "$p" in /*) ;; *) p="$REPO/$p" ;; esac
        CKPTS[$i]="$n:$p"
    done
fi
rc_all=0
for spec in "${CKPTS[@]}"; do
    name=${spec%%:*}; ckpt=${spec#*:}
    out="$REPO/runs/eval_val99/$name"
    # The per-epoch copy, not val_state.json: that one is rewritten after every
    # batch, so it also exists for a run that died halfway.
    if compgen -G "$out/val_state_epoch*_step*.json" >/dev/null; then
        echo "== $name: already done, skipping"; continue
    fi
    if [ ! -f "$ckpt" ]; then echo "!! $name: no checkpoint at $ckpt"; rc_all=1; continue; fi
    rm -rf "$out"                    # a half-finished earlier attempt, never results
    echo "== $name: $ckpt -> $out"
    # EVAL_MAX_SEQS=1 evaluates query-only (the MSA arms), like ls6_eval_msa.slurm.
    depth_arg=""; [ -n "${EVAL_MAX_SEQS:-}" ] && depth_arg=" data.max_seqs=$EVAL_MAX_SEQS"
    # EVAL_EXTRA appends arbitrary config overrides. Running the confidence head
    # during validation needs ALL FOUR of these (verified working, job 3625699):
    #   EVAL_EXTRA="model.confidence_prediction=true \
    #               model.confidence_imitate_trunk=true \
    #               model.alpha_pae=1 \
    #               model.validation_args.run_confidence_sequentially=true"
    # Each one was found by a separate failed job, because this repo's eval
    # config descends from a structure-only config and omits every key the
    # confidence path needs. Boltz's own confidence.yaml sets all of them.
    #   without confidence_imitate_trunk: ConfidenceModule is built through the
    #     branch that does not pass pairformer_args (model.py:244), TypeError at
    #     instantiation.
    #   without alpha_pae > 0: compute_pae is false so the module never emits
    #     "pae", while the validation loss reads out["pae"] unconditionally.
    #     KeyError: 'pae'.
    #   run_confidence_sequentially lowers peak memory, which matters because
    #     imitate_trunk builds a trunk-sized module.
    #
    # ONLY USE THIS ON data/assets/boltz1_conf.ckpt. Checked 2026-11-30 by
    # reading the checkpoint pickles: boltz1_conf.ckpt holds 6162
    # confidence_module keys, runs/ls6_msa_abrupt/last.ckpt holds ZERO, because
    # every fine-tune here trained with confidence_prediction false so the
    # module was never instantiated. train.py:161 loads with strict=False, so a
    # fine-tuned checkpoint silently gets a randomly initialised confidence head
    # and emits confidence numbers that look like data. There is no warning.
    #
    # This matters because every other field in the per-record rows is computed
    # against the truth, so "best of N" and "pick the better checkpoint" can
    # only ever be oracles. Confidence is the one non-oracle signal available,
    # and it is available for pretrained only.
    extra_arg=""; [ -n "${EVAL_EXTRA:-}" ] && extra_arg=" $EVAL_EXTRA"
    _ea="pretrained=$ckpt validation_only=true disable_checkpoint=true$depth_arg$extra_arg"
    echo "   EVAL_MAX_SEQS=${EVAL_MAX_SEQS:-<unset>}"
    echo "   EVAL_EXTRA=${EVAL_EXTRA:-<unset>}"
    echo "   STRUCTURE_DUMP_IDS=${STRUCTURE_DUMP_IDS:-<unset>}"
    echo "   BOLTZ_SEED=${BOLTZ_SEED:-<default>}"
    echo "   EXTRA_ARGS=$_ea"
    RUN_DIR="$out" EXTRA_ARGS="$_ea" \
        bash scripts/ls6_unfrozen.slurm || { echo "!! $name failed"; rc_all=1; }
done
exit $rc_all
