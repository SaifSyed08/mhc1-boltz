#!/bin/bash
#----------------------------------------------------------------------------
# CLASH-GUIDANCE PILOT, derived from scripts/ls6_unfrozen.slurm with the patch-state
# guard and the `cd boltz-src` line changed to point at boltz-src-clashguid (a
# separate clone -- see the guard comment below for why) and nothing else in the
# launch machinery touched. validation_only=true is always passed via EXTRA_ARGS
# by the caller, so this never trains or writes a checkpoint.
#----------------------------------------------------------------------------

#SBATCH -J mhc1-clashg
#SBATCH -o logs/clashguid.%j.out
#SBATCH -e logs/clashguid.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 00:30:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -euo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"

# Environment prep (module hygiene, PYTHONPATH, user-site). See scripts/ls6_env.sh.
source "$REPO/scripts/ls6_env.sh"
source "$REPO/.venv-ls6/bin/activate"
# ls6_env.sh unsets PYTHONPATH; re-set it here, AFTER activation, to shadow the
# venv's editable install (which points at the real boltz-src, carrying its own
# unrelated "targetdist" state -- see the guard comment below) with this pilot's
# isolated clone. `import boltz` then resolves under boltz-src-clashguid/src
# without touching the venv's editable-install pointer at all.
export PYTHONPATH="$REPO/boltz-src-clashguid/src"
ls6_env_report

# This pilot script is DELIBERATELY ISOLATED from scripts/ls6_unfrozen.slurm's own
# guard: it runs against boltz-src-clashguid, a separate clone built for the clash-
# guidance pilot (reports/PLAN_clash_guidance_pilot.md), NOT the shared boltz-src
# tree (which carries its own independently-declared, currently-live states -- as
# of 2026-12-22 that is "targetdist", Ernest's target-distance restraint work from
# the 2026-12-15 call, and this script must never touch it). boltz-src-clashguid
# was built once by applying, in order: training-path, parent_typing, basin-init
# (git apply --fuzz=3; its own patch file has drifted against the currently
# vendored training-path.patch, same symptom as parent_typing below, not
# investigated further since basin-init is inert without BOLTZ_INIT_COORDS),
# drop-leaving, keyed-noise, atom-typing, contrast, bondproj, then
# patches/clash_guidance_patch.py. The resulting diff is declared once, here, as
# patches/boltz-src-with-clashguid.expected.diff -- NOTE this is only ONE lineage
# off the shared tree's much longer history (it does not include carry/afred/
# potfix*/targetdist, none of which this pilot's mechanism touches or needs).
_bsrc=$(git -C boltz-src-clashguid diff | grep -v '^index ' || true)
_declared=""
if [ -f patches/boltz-src-with-clashguid.expected.diff ] && \
   [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-clashguid.expected.diff || true)" ]; then
    _declared="training-path + parent_typing + basin-init + drop-leaving + keyed-noise + atom-typing + contrast + bondproj + clashguid"
fi
if [ -z "$_declared" ]; then
    echo "!! boltz-src-clashguid matches no declared state (expected: clashguid)."
    echo "!! It was modified since patches/boltz-src-with-clashguid.expected.diff was"
    echo "!! written, or never matched it. Rebuild from scratch rather than guessing:"
    echo "!!   see the comment above this guard for the exact patch-application order."
    exit 1
fi
echo "boltz-src patch state: $_declared"

# Active-features banner: every QC/guidance env var this launcher conditionally
# passes through, printed once here so a missing one is visible near the top of
# any future log instead of discovered hours later via an unrelated check.
# Added after two DIFFERENT vars (BOLTZ_BOND_PROJECT, STRUCTURE_DUMP_IDS) were
# each silently left unset across relaunches tonight -- both are silent-off by
# design in their own modules, with no downstream error, so the only prior
# signal was check_chem_validity.py failing hours later on structures that had
# already "completed successfully" and reported a plausible val/rmsd.
echo "active features:"
echo "  BOLTZ_INIT_COORDS=${BOLTZ_INIT_COORDS:-off} BOLTZ_INIT_FRAC=${BOLTZ_INIT_FRAC:-off}"
echo "  BOLTZ_CLASH_GUIDANCE_W=${BOLTZ_CLASH_GUIDANCE_W:-off} BOLTZ_CLASH_GUIDANCE_SITE=${BOLTZ_CLASH_GUIDANCE_SITE:-off}"
echo "  BOLTZ_ENERGETICS_GUIDANCE_W=${BOLTZ_ENERGETICS_GUIDANCE_W:-off} BOLTZ_ENERGETICS_GUIDANCE_SITE=${BOLTZ_ENERGETICS_GUIDANCE_SITE:-off}"
echo "  BOLTZ_KEYED_NOISE=${BOLTZ_KEYED_NOISE:-off}"
echo "  BOLTZ_BOND_PROJECT=${BOLTZ_BOND_PROJECT:-off} BOLTZ_BOND_SIGMA_MAX=${BOLTZ_BOND_SIGMA_MAX:-off}"
echo "  STRUCTURE_DUMP_IDS=${STRUCTURE_DUMP_IDS:-off}"

# Both overridable so scripts/ls6_ddp_smoke.slurm can run this exact launch
# path against a scratch directory with a few batches.
RUN_DIR="${RUN_DIR:-$REPO/runs/clashguid_pilot}"
read -r -a EXTRA <<< "${EXTRA_ARGS:-}"
mkdir -p "$RUN_DIR"

# NOT pinning CUDA_VISIBLE_DEVICES here: this run uses all three GPUs on the
# node via DDP (trainer.devices: 3), and pinning to 0 would hide the other two
# and silently drop throughput back to 1x while the config claimed otherwise.
export NCCL_DEBUG=WARN
export PYTHONUNBUFFERED=1
export BOLTZ_CHUNK_IN_TRAINING=1
export PYTORCH_ALLOC_CONF=expandable_segments:True
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

echo "node   : $(hostname)"
echo "job    : ${SLURM_JOB_ID:-?}"
echo "gpus   : $(nvidia-smi --query-gpu=name --format=csv,noheader | wc -l) x $(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader | head -1)"
echo "started: $(date)"
# gpu-a100-small hands out VIRTUAL nodes (v-prefixed hostnames) whose CPU
# flags do not include what the login-node-built numpy wheel needs:
#   NumPy was built with baseline optimizations (X86_V2) but your machine
#   doesn't support (X86_V2)
# Real compute nodes (c-prefixed) are fine. Print the flags either way.
echo "cpu    : $(lscpu | grep -i '^model name' | head -1 | cut -d: -f2- | xargs)"
echo "x86-v2 : $(grep -qE 'sse4_2' /proc/cpuinfo && echo yes || echo NO)"

ARGS=("output=$RUN_DIR" ${EXTRA[@]+"${EXTRA[@]}"})   # bash<4.4-safe empty expansion
# Resume from the newest checkpoint if there is one. train.py ignores
# `pretrained` when `resume` is set, which is correct -- we want the optimizer
# state back, not a fresh load of the pretrained weights.
CKPT=$(ls -t "$RUN_DIR"/last.ckpt "$RUN_DIR"/checkpoints/last.ckpt 2>/dev/null | head -1 || true)
if [ -n "$CKPT" ]; then
    # A checkpoint carries its optimizer AND LR-SCHEDULER state. Resuming into a
    # config whose learning rate has changed silently restores the OLD schedule
    # and the new max_lr/warmup never take effect -- the run looks like it used
    # the new settings and did not. That is unfalsifiable from the logs, so
    # require it to be asked for explicitly.
    if [ "${ALLOW_RESUME:-0}" = "1" ]; then
        echo "RESUMING from $CKPT (ALLOW_RESUME=1)"
        ARGS+=("resume=$CKPT")
    else
        # Was "rm -rf $RUN_DIR (start clean, what you usually want)", which would
        # have deleted the finished 47 h unfrozen run. Starting clean is
        # right only when the LR settings changed; when only parallelism or
        # memory settings did, resuming is. Never suggest deleting results.
        echo "!! A checkpoint exists at $CKPT but ALLOW_RESUME is not set."
        echo "!! Resuming restores that checkpoint's LR scheduler state, overriding"
        echo "!! max_lr/lr_warmup_no_steps in the config. If those did NOT change:"
        echo "!!     sbatch --export=ALL,ALLOW_RESUME=1 scripts/ls6_unfrozen.slurm"
        echo "!! If they did, move the old run aside (do not delete it):"
        echo "!!     mv $RUN_DIR ${RUN_DIR}_\$(date +%m%d)"
        exit 1
    fi
else
    echo "fresh start from the pretrained checkpoint"
fi

cd boltz-src-clashguid
# Overridable so a caller can validate checkpoints through this same launch
# path with a different split.
CONFIG="${CONFIG:-../configs/mhc1_finetune_ls6_unfrozen.yaml}"
NGPU=$(awk '$1 == "devices:" { print $2; exit }' "$CONFIG")
case "$NGPU" in ''|*[!0-9]*) echo "!! cannot read trainer.devices from $CONFIG"; exit 1 ;; esac

# Launch through torchrun, NOT plain python. Inside a Slurm job Lightning sees
# SLURM_NTASKS, picks SLURMEnvironment, and assumes srun already started one
# process per GPU (creates_processes_externally=True; world_size=SLURM_NTASKS).
# With `-n 1` that is ONE process: `devices: 3` then trains on GPU 0 alone at a
# third of the effective batch, and nothing errors
# (lightning_fabric/plugins/environments/slurm.py, PL 2.4). torchrun is checked
# BEFORE Slurm (TorchElasticEnvironment has priority) and starts the processes.
# torchrun would otherwise force OMP_NUM_THREADS=1 per process; 16 x 3 ranks
# stays well inside the node's 128 cores.
export OMP_NUM_THREADS=16
echo "launch : torchrun --nproc_per_node=$NGPU"
torchrun --standalone --nnodes=1 --nproc_per_node="$NGPU" \
    scripts/train/train.py "$CONFIG" "${ARGS[@]}"
echo "finished: $(date)"
