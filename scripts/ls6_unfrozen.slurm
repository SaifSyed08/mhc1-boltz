#!/bin/bash
#----------------------------------------------------------------------------
# The fine-tune, on Lonestar6. Submitted automatically by scripts/ls6_pipeline.sh
# with a dependency on the baseline job, so it only starts if the baseline
# reproduced.
#
# Resumes itself: if runs/ls6_finetune/last.ckpt exists it is passed as resume=,
# so re-queueing this script continues rather than restarting.
#----------------------------------------------------------------------------

#SBATCH -J mhc1-unfroz
#SBATCH -o logs/unfrozen.%j.out
#SBATCH -e logs/unfrozen.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 48:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -euo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"

# Environment prep (module hygiene, PYTHONPATH, user-site). See scripts/ls6_env.sh.
source "$REPO/scripts/ls6_env.sh"
source "$REPO/.venv-ls6/bin/activate"
ls6_env_report

# boltz-src is patched once, at clone time, so a later patch update never reaches
# it by itself: LS6 trained for two weeks on a train.py missing a hunk. Refuse to
# spend a 48 h allocation on code that is not what the repo says it is.
# TWO patch states are legitimate since the typing arms exist: the training
# patch alone, or the training patch plus patches/parent_typing.py. Accept
# either BY NAME and refuse anything else -- the guard's job is to refuse
# UNDECLARED drift, not to forbid a second declared patch. Job 3665999 died
# here after the typing patch was applied, which was the guard working
# correctly against a state nobody had declared.
_bsrc=$(git -C boltz-src diff | grep -v '^index ' || true)
_declared=""
if [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-v1.0.0-training-path.patch || true)" ]; then
    _declared="training-path"
elif [ -f patches/boltz-src-with-typing.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-typing.expected.diff || true)" ]; then
    _declared="training-path + parent_typing"
elif [ -f patches/boltz-src-with-basin.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-basin.expected.diff || true)" ]; then
    # THIRD declared state, added 2026-12-11: the typing state plus the
    # basin-init hunks in diffusion.py (patches/boltz-v1.0.0-basin-init.patch).
    # That patch is inert unless BOLTZ_INIT_COORDS is set in the environment, so
    # every run that does not set it behaves exactly as the typing state does --
    # which is why ordinary eval jobs are allowed to proceed from here rather
    # than being made to revert it first. Job 3669837 (bon100) and the five
    # basin jobs all died at this guard before the state was declared.
    _declared="training-path + parent_typing + basin-init"
elif [ -f patches/boltz-src-with-leaving.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-leaving.expected.diff || true)" ]; then
    # FOURTH declared state, added 2026-12-12: the basin state plus upstream's
    # leaving-atom fix in schema.py (patches/drop_leaving_atoms.py, cherry-picked
    # from upstream 700826c / PR #349, which landed after our v1.0.0 tag).
    # Inert unless BOLTZ_DROP_LEAVING_ATOMS=1 is set, so every run that does not
    # set it behaves exactly as the basin state does -- hence ordinary jobs
    # proceed from here rather than being made to revert it.
    # NOTE the parse cache: this patch acts at parse time and main.py skips
    # parsing when <out_dir>/processed/manifest.json already covers the ids, so
    # a run that flips the flag against a reused out_dir silently reuses the old
    # 11-atom SEP. Use a fresh out_dir and verify the atom count in the output.
    _declared="training-path + parent_typing + basin-init + drop-leaving"
elif [ -f patches/boltz-src-with-keyed.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-keyed.expected.diff || true)" ]; then
    # FIFTH declared state, added 2026-12-13: the drop-leaving state plus
    # atom-identity-keyed diffusion noise in diffusion.py
    # (patches/keyed_noise_patch.py, backed by src/keyed_noise.py and
    # tests/test_keyed_noise.py).
    #
    # Inert unless BOLTZ_KEYED_NOISE=1 is set -- the patch reads the env var at
    # the top of sample() and otherwise takes upstream's torch.randn path
    # verbatim -- so every job that does not set it behaves exactly as the
    # drop-leaving state does, and ordinary jobs proceed from here.
    #
    # WHY THE STATE EXISTS. Upstream draws noise by POSITION in the RNG stream.
    # A phosphopeptide carries four atoms (P, O1P, O2P, O3P) its unmodified
    # counterpart does not, so two runs sharing a BOLTZ_SEED do NOT give their
    # shared atoms the same noise -- see RETRACTION_selection_not_ruled_out.md
    # section 4. Every paired-state comparison in this project has therefore
    # varied the chemistry and the entire noise field together, against a
    # same-recipe run-to-run median of 0.171 A. Keyed noise makes the field a
    # function of atom identity, so a paired run differs in the chemistry and
    # in nothing else.
    #
    # REFUSES fk_steering (CHEM_POTENTIALS=on): Feynman-Kac resampling permutes
    # trajectory rows mid-run, which breaks the sample-index correspondence the
    # coupling rests on. The patch raises rather than decoupling silently.
    _declared="training-path + parent_typing + basin-init + drop-leaving + keyed-noise"
elif [ -f patches/boltz-src-with-atomtyping.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-atomtyping.expected.diff || true)" ]; then
    # SIXTH DECLARED STATE: keyed noise PLUS atom-parent typing.
    # patches/atom_parent_typing.py, armed by BOLTZ_ATOM_TYPING=off|parent|shared|sham.
    #
    # WHAT IT CHANGES. Upstream tokenises a non-standard residue one token per
    # atom and hard-codes every one of those tokens to res_type=unk;
    # res["res_type"], which the preprocessed data carries, is never read. This
    # patch supplies the PARENT standard residue's type (SEP->SER, TPO->THR,
    # PTR->TYR, OSE->SER, E7P->SER) on those per-atom tokens and changes nothing
    # else -- no tokenisation change, no atom list change, no reference
    # conformer change. Reference geometry was verified intact beforehand:
    # ref_space_uid is keyed on the residue rather than the token, and SEP's
    # conformer has OG-P at 1.706 A (RESULT_identity_xor_geometry.md addenda).
    #
    # DISTINCT FROM the older `parent_typing` state above, which flips the
    # residue to is_standard and collapses its ten atoms into ONE token. That
    # route detached the phosphate at 3.9-4.2 A in 120/120 samples. This one
    # keeps the per-atom tokens, so it does not take that risk.
    #
    # The `sham` arm (res_type=TRP for every modified residue) is the
    # specificity control and the run is uninterpretable without it: identical
    # atoms, identical tokenisation, only the identity wrong.
    #
    # An unrecognised BOLTZ_ATOM_TYPING value RAISES rather than defaulting to
    # off, so a typo cannot silently produce a baseline arm wearing a
    # treatment's name.
    _declared="training-path + parent_typing + basin-init + drop-leaving + keyed-noise + atom-typing"
elif [ -f patches/boltz-src-with-contrast.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-contrast.expected.diff || true)" ]; then
    # SEVENTH DECLARED STATE: keyed noise + atom-typing + CONTRAST GUIDANCE.
    # patches/contrast_guidance_patch.py, armed by BOLTZ_CONTRAST_PAIRS (unset = off).
    #
    # Evaluates a phospho record's PARTNER denoiser on the SAME noisy coordinates as
    # the record's own trajectory and adds w * (D_B - D_A) on the shared atoms, so
    # the difference is the conditioning effect and not two diverging chains.
    # Inert when BOLTZ_CONTRAST_PAIRS is unset, so declaring it changes no other
    # job. REQUIRES BOLTZ_KEYED_NOISE=1 and refuses without it; refuses fk_steering.
    # BOLTZ_CONTRAST_PAIRS without BOLTZ_CONTRAST_W raises rather than defaulting
    # the strength, because an unstated w would make an arm's name a lie.
    _declared="training-path + parent_typing + basin-init + drop-leaving + keyed-noise + atom-typing + contrast"
elif [ -f patches/boltz-src-with-bondproj.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-bondproj.expected.diff || true)" ]; then
    # EIGHTH DECLARED STATE: the contrast state plus EXPLICIT COVALENT-BOND PROJECTION.
    # patches/bond_projection_patch.py, armed by BOLTZ_BOND_PROJECT=cn|bb (unset = off),
    # which also requires BOLTZ_BOND_SIGMA_MAX: the window is a decision, not a default.
    #
    # Projects the denoised prediction onto flat-bottom bands for the inter-residue
    # C(i)-N(i+1) bond (and, in bb mode, N-CA and CA-C), at every step with sigma <=
    # BOLTZ_BOND_SIGMA_MAX, after guidance and before the update. A bond inside its band
    # is untouched bit-for-bit, so the state is inert when the variable is unset.
    # Added because amplified contrast guidance broke peptide bonds (intact samples
    # 36% -> 6%) and Boltz's own potentials do not enforce this bond.
    _declared="training-path + parent_typing + basin-init + drop-leaving + keyed-noise + atom-typing + contrast + bondproj"
elif [ -f patches/boltz-src-with-carry.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-carry.expected.diff || true)" ]; then
    # NINTH DECLARED STATE: the bondproj state plus RIGID-MOTION REMOVAL and PHOSPHATE CARRY
    # for contrast guidance (patches/contrast_carry_patch.py), armed by
    # BOLTZ_CONTRAST_REMOVE_RIGID=1 / BOLTZ_CONTRAST_CARRY=1 (unset = off, inert).
    # Added after measuring (i) 87% of |D_B - D_A|^2 is rigid motion at sigma >= 30 and
    # (ii) guidance moves OG a median 0.49 A (p90 1.8 A) while leaving the unshared phosphate
    # atoms where they were, which stretches the O-P bond by w times that.
    _declared="training-path + parent_typing + basin-init + drop-leaving + keyed-noise + atom-typing + contrast + bondproj + carry"
elif [ -f patches/boltz-src-with-staterestraint.expected.diff ] && \
     [ "$_bsrc" = "$(grep -v '^index ' patches/boltz-src-with-staterestraint.expected.diff || true)" ]; then
    # TENTH DECLARED STATE: the bondproj state plus the P4-P5/P4-P7 state-defining
    # distance restraints (patches/state_restraint_patch.py), armed by
    # BOLTZ_RESTRAINT_P4P5_TARGET / BOLTZ_RESTRAINT_P4P7_TARGET (unset = off, inert).
    # Eval-time only (scripts/ls6_staterestraint_smoke.slurm and, eventually,
    # PLAN_state_defining_distance_restraint.md's pilot) -- recognized here so a
    # fine-tune job accidentally run against this checkout state fails loudly with
    # a NAME, not with "matches no declared patch state".
    _declared="training-path + parent_typing + basin-init + drop-leaving + keyed-noise + atom-typing + contrast + bondproj + carry + staterestraint"
fi
if [ -z "$_declared" ]; then
    echo "!! boltz-src matches no declared patch state. Sync with:"
    echo "!!   git -C boltz-src checkout -- . && git -C boltz-src apply ../patches/boltz-v1.0.0-training-path.patch"
    echo "!! and, for the basin-init arm, additionally:"
    echo "!!   git -C boltz-src apply ../patches/boltz-v1.0.0-basin-init.patch"
    echo "!! and, for the typing arms, additionally:"
    echo "!!   python3 patches/parent_typing.py ."
    echo "!! and, for the keyed-noise arm, additionally:"
    echo "!!   python3 patches/keyed_noise_patch.py ."
    echo "!! If you changed boltz-src on purpose, declare a NEW state by name:"
    echo "!!   git -C boltz-src diff > patches/boltz-src-with-<yourstate>.expected.diff"
    echo "!! for the atom-typing state: additionally apply"
    echo "!!   python3 -I patches/atom_parent_typing.py --apply"
    echo "!! then add an elif for it above. Do NOT overwrite an existing"
    echo "!! expected diff: that silently redefines a state other runs rely on."
    exit 1
fi
echo "boltz-src patch state: $_declared"

# Both overridable so scripts/ls6_ddp_smoke.slurm can run this exact launch
# path against a scratch directory with a few batches.
RUN_DIR="${RUN_DIR:-$REPO/runs/ls6_unfrozen}"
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

cd boltz-src
# Overridable so scripts/ls6_eval_val99.slurm can validate checkpoints through
# this same launch path with a different split.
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
