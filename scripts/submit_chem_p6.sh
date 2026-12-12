#!/bin/bash
#----------------------------------------------------------------------------
# THE P6 DIRECTION EXPERIMENT. Two seeds, potentials ON, OXT pruned, n=15.
#
# WHAT IT TESTS, stated before it runs.
#
# `scripts/chem_truth_direction.py` on the existing n=5 potentials-OFF arms
# found exactly one arm whose conformational response points toward the
# crystallographic effect of phosphorylation by more than a random direction
# does: `sep6`, a single phosphate at peptide position 6 -- the position the
# deposits actually evert.
#
#     arm         axis    cos     proj       (|t| = 7.316 A, random-|cos| 95th = 0.355)
#     sep6        P4+P6  +0.372  +1.362 A    CI [+0.316,+0.422]
#     sep4_sep6   P4+P6  +0.225  +0.807 A    CI [+0.062,+0.391]
#     ala4_ala6   P4+P6  +0.103  +0.319 A    arity control
#     asp6        P4+P6  -0.145  -1.172 A    phosphomimetic, wrong way
#     ala6        P4+P6  -0.168  -1.380 A
#     asn6        P4+P6  -0.293  -2.310 A
#
# So at position 6 every NON-phosphate substitution moves away from the
# phospho conformer and the phosphate moves toward it. That is the only
# chemistry-specific directional signal in the project. It is also measured at
# n=5, with steering potentials OFF -- which means the phospho arms carried the
# internal-OXT defect and an unenforced phosphoester -- and against a deposit
# whose chemistry it does not match (no structure carries SEP at 6 alone).
#
# This run removes the two defects that are removable: potentials ON and
# BOLTZ_PARENT_TYPING=prune (curated atom set, OXT dropped, upstream's UNK
# typing kept -- the best unconditioned config on record, STATUS.md). It
# triples n and repeats the whole thing at a second seed, because a seed effect
# of +0.149 A on a single arm has already been measured in this project and is
# the same size as effects being claimed.
#
# WHAT WOULD FALSIFY IT. The signal is specific if `sep6` keeps a positive
# cosine while `ala6`/`asn6`/`asp6`/`glu6` stay negative, in BOTH seeds. If the
# whole P6 ladder goes positive, the response is to substitution at 6 and not
# to the phosphate. If `sep6`'s cosine falls below 0.355 it is a random
# direction and there is nothing here.
#
# The P4 arms ride along to settle the phosphomimetic question properly: at
# n=5 `asp4` bought nothing (cos -0.092, gain -0.036 A) and `glu4` was actively
# harmful (cos -0.430, proj -3.874 A) despite being the LARGEST response in the
# whole set (2.447 A vs ala4, 7.8x null, RESULT_chem_intervention.md). An
# in-vocabulary charge surrogate is the cheapest conceivable fix for
# phospho-blindness and it needs killing or confirming at adequate n.
#
# COST. 11 arms x 15 samples x 2 seeds, ~500 tokens, 200 sampling steps.
# The potentials-on arms of job 3672142-5 ran 10 samples of one arm in 6-8 min,
# so budget ~10 min per arm, ~110 min per seed. Two jobs, parallel, -t 04:00:00
# on gpu-a100 (NOT gpu-a100-dev: that partition caps at 2 h and 3 queued).
#
# WHY TWO JOBS RATHER THAN ONE LOOP OVER SEEDS. CHEM_OUT carries no seed, so a
# second seed written to the same root would be seen by the resume guard as
# "already there, skipping" and the second seed would silently never run --
# while the directory looked full. Separate roots, one per seed.
#
# USAGE
#   bash scripts/submit_chem_p6.sh            # submits both, arms a watcher
#   DRY=1 bash scripts/submit_chem_p6.sh      # print the commands only
#----------------------------------------------------------------------------
set -uo pipefail

REPO="${REPO:-/work/11751/saifsyed/ls6/mhc1-boltz}"
ARMS="none sep4 asp4 glu4 sep6 asp6 asn6 ala6 glu6 sep4_sep6 ala4_ala6"
SAMPLES="${SAMPLES:-15}"
SEEDS="${SEEDS:-20261212 20261213}"

cd "$REPO" || exit 1

# The arms must EXIST as built inputs, or the loop silently predicts nothing
# for them and the resume guard reports success. chem_intervention_build.py
# writes one yaml per arm; asn4 and gln4 are defined in that script but have
# never been built or run, so a typo in ARMS is a live failure mode.
python3 scripts/chem_intervention_build.py --out data/chem_intervention >/dev/null || exit 1
missing=""
for a in $ARMS; do
    [ -f "data/chem_intervention/$a.yaml" ] || missing="$missing $a"
done
if [ -n "$missing" ]; then
    echo "!! no input yaml for:$missing"
    echo "!! available: $(cd data/chem_intervention && ls *.yaml | sed 's/.yaml//' | tr '\n' ' ')"
    exit 1
fi
echo "all $(echo $ARMS | wc -w | tr -d ' ') arms have inputs"

# Verify the typing patch is actually in boltz-src. BOLTZ_PARENT_TYPING=prune
# is read by const.py's shim; without the patch the variable is ignored and the
# run reproduces upstream while the log claims `typing: prune`. That is the
# exact shape of failure the repo's first rule is about -- a job that COMPLETED
# is not a job that ran the experiment.
if ! grep -q "PARENT_TYPING_MODE" boltz-src/src/boltz/data/const.py; then
    echo "!! boltz-src is NOT patched for parent typing; BOLTZ_PARENT_TYPING"
    echo "!! would be silently ignored. Apply with:"
    echo "!!   python3 patches/parent_typing.py ."
    exit 1
fi
echo "parent_typing patch: present"

# And that the basin patch, which is applied in the same declared state, is OFF.
# It is gated on BOLTZ_INIT_COORDS being non-empty; an inherited value would
# replace the diffusion's initial noise and invalidate every arm at once.
if [ -n "${BOLTZ_INIT_COORDS:-}" ]; then
    echo "!! BOLTZ_INIT_COORDS is set ('$BOLTZ_INIT_COORDS'); the basin-init"
    echo "!! patch would override the sampler's initial coordinates. Unset it."
    exit 1
fi
echo "basin-init: off"

jobs=""
for seed in $SEEDS; do
    tag="s${seed: -4}"
    out="runs/chem_p6/$tag"
    cmd=(sbatch -p gpu-a100 -t 04:00:00 -A MCB26003 --export=ALL
         -J "chemp6-$tag" scripts/ls6_chem_intervention.slurm)
    if [ -n "${DRY:-}" ]; then
        echo "CHEM_OUT=$out CHEM_SEED=$seed BOLTZ_SEED=$seed CHEM_SAMPLES=$SAMPLES \\"
        echo "  CHEM_POTENTIALS=on BOLTZ_PARENT_TYPING=prune \\"
        echo "  CHEM_ARMS=\"$ARMS\" CHEM_CKPTS=\"pre:$REPO/data/assets/boltz1_conf.ckpt\" \\"
        echo "  ${cmd[*]}"
        continue
    fi
    id=$(CHEM_OUT="$out" CHEM_SEED="$seed" BOLTZ_SEED="$seed" \
         CHEM_SAMPLES="$SAMPLES" CHEM_POTENTIALS=on \
         BOLTZ_PARENT_TYPING=prune CHEM_ARMS="$ARMS" \
         CHEM_CKPTS="pre:$REPO/data/assets/boltz1_conf.ckpt" \
         "${cmd[@]}" | awk '{print $NF}')
    echo "submitted $id  seed=$seed  out=$out"
    jobs="$jobs $id"
done

[ -n "${DRY:-}" ] && exit 0
echo
echo "JOBS=\"$(echo $jobs | xargs)\""
echo "watch with: JOBS=\"$(echo $jobs | xargs)\" bash scripts/watch_ls6.sh"
echo "score with (on the Mac, after pulling):"
echo "  .venv/bin/python -I scripts/chem_truth_direction.py \\"
echo "      --root ~/work/ls6-pull/chem_p6/s2612 --crystals ~/work/structures"
