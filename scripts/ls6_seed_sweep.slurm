#!/bin/bash
# ======================================================================
# IS 7ciq/7cir's RECOVERY REPRODUCIBLE AT ALL? Four more keyed-noise seeds.
#
# WHY. Across three seeds, w=2 + whole-residue projection gave 7ciq/7cir 0.337, 0.302 and 0.155 A
# (bar 0.285), the last with directional agreement 28/50 -- a sign-test p of 0.24, i.e. chance --
# while 7ciq/7dyn held at 0.378, 0.560 and 0.448 (RESULT_replication_seeds.md). Three points cannot
# say whether 0.155 is an outlier or whether 0.337 was. This adds four seeds so the question can be
# answered rather than argued.
#
# BOTH PAIRS, SAME ARMS. 7ciq is the partner of both, so carrying 7dyn costs one extra record per
# arm and buys a within-seed comparison: at a seed where 7cir fails, does 7dyn still hold? That
# distinguishes "this seed was bad" from "this pair is fragile".
#
# WHAT IS NOT HERE: the controls (7s7e/7s7f, 7s8f/7s8a) and 4nny/4nnx. Specificity therefore cannot
# be computed from this run and must not be quoted from it. The question is reproducibility of one
# number, and the five-record arms already answered specificity at three seeds (2.88-2.95).
#
# NOTHING IS TUNED. Same projection, same bands, same sigma window, same w, same sample count as
# bp_r2. Only BOLTZ_SEED changes.
# ======================================================================
#SBATCH -J mhc1-sweep
#SBATCH -o logs/sweep.%j.out
#SBATCH -e logs/sweep.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"; cd "$REPO"
source "$REPO/scripts/ls6_env.sh"
source "$REPO/.venv-ls6/bin/activate"

# ---- scored(): run a scorer, CHECK IT, then filter for display -----------------------
# Audit blocker 13 (2026-12-14). Every scoring call in these scripts was of the form
#   python3 -I scripts/score_x.py ARM | sed -n '/^RESPONSIVE/,/^PER-POSITION/p'
# which has two independent fail-open paths: the filter discards any `!!` line the scorer
# printed, and the pipeline's exit status is sed's, not the scorer's, so `rc` is never
# touched. A scorer that crashed outright printed NOTHING and the job still reported
# `done rc=0`. scored() captures the raw output, tests the scorer's own status and greps
# the unfiltered text for `!!`, and only then applies the display filter.
# Usage: scored <label> <filter-cmd...> -- <scorer-cmd...>
scored() {
  local label="$1"; shift
  local filt=(); local cmd=()
  while [ "$1" != "--" ]; do filt+=("$1"); shift; done
  shift
  cmd=("$@")
  local raw; raw=$(mktemp)
  "${cmd[@]}" >"$raw" 2>&1
  local st=$?
  if [ $st -ne 0 ]; then
    echo "!! $label: scorer exited $st"
    sed -n '1,40p' "$raw"
    rc=1
  fi
  if grep -qE '^!!' "$raw"; then
    echo "!! $label: the scorer printed its own failure line(s):"
    grep -E '^!!' "$raw"
    rc=1
  fi
  if [ ! -s "$raw" ]; then
    echo "!! $label: the scorer produced NO output at all"
    rc=1
  fi
  if [ ${#filt[@]} -gt 0 ]; then "${filt[@]}" <"$raw"; else cat "$raw"; fi
  rm -f "$raw"
}

FEATS="$WORK/ct_feats"
SEEDS="${SWEEP_SEEDS:-20261217 20261218 20261219 20261220}"
echo "seed sweep $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)  seeds=$SEEDS"
python3 -I scripts/check_chem_validity.py --self-test || { echo "!! gate self-test failed"; exit 1; }
for t in keyed_noise contrast_guidance bond_projection peptide_plane residue_projection; do
    python3 -I tests/test_$t.py | tail -1 | grep -q "every mutant was caught" \
        || { echo "!! tests/test_$t.py fails"; exit 1; }
done
python3 -I scripts/check_ref_conformer.py "$FEATS" runs/eval_val99/ref5_w0 "7cir,7dyn" 0.10 0.22 \
    || { echo "!! reference-conformer pre-flight failed"; exit 1; }

rc=0; ARMS=""
for SEED in $SEEDS; do
    parm="sweep_s${SEED}_partner"; pd="runs/eval_val99/$parm"
    [ -e "$pd" ] && mv "$pd" "${pd}_stale_$(date +%s)"
    echo; echo "######## arm=$parm  seed=$SEED  partner 7ciq, unprojected, unguided  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 BOLTZ_BOND_PROJECT=off \
    EVAL_CONFIG=../configs/mhc1_eval_phosbench_sw1a_s50.yaml \
    EVAL_CKPTS="$parm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED="$SEED" \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $parm failed"; rc=1; }
    [ -f "$pd/structures/7ciq/coords.npz" ] || { echo "!! $parm: 7ciq dump missing"; rc=1; }

    for W in 0 2; do
        arm="sweep_s${SEED}_w${W}"; d="runs/eval_val99/$arm"
        [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
        echo; echo "######## arm=$arm  seed=$SEED  w=$W  project=resid  $(date +%H:%M:%S)"
        BOLTZ_KEYED_NOISE=1 \
        BOLTZ_BOND_PROJECT=resid BOLTZ_BOND_SIGMA_MAX=30 \
        BOLTZ_CONTRAST_PAIRS="7cir:7ciq,7dyn:7ciq" BOLTZ_CONTRAST_W="$W" BOLTZ_CONTRAST_FEATS="$FEATS" \
        EVAL_CONFIG=../configs/mhc1_eval_phosbench_sw2_s50.yaml \
        EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
        STRUCTURE_DUMP_IDS=all BOLTZ_SEED="$SEED" \
        BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
            bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc=1; }
        for r in 7cir 7dyn; do
            [ -f "$d/structures/$r/coords.npz" ] || { echo "!! $arm: $r dump missing"; rc=1; }
        done
        ln -sfn "$REPO/$pd/structures/7ciq" "$d/structures/7ciq"
        ARMS="$ARMS $arm"
    done
done
nseeds=$(echo $SEEDS | wc -w)
tot=$(grep -c "^\[bondproj\] mode=resid" logs/sweep.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$tot" -ge $(( nseeds * 2 * 2 )) ] || { echo "!! only $tot resid banners for $nseeds seeds x 2 arms x 2 records"; rc=1; }
# Blocker 12 (audit 2026-12-14): the count above is of CONFIGURATION banners, printed
# before any step runs -- a sigma window that never opened, or an empty bond set, passed
# it. Assert EXECUTION too: the patch prints "projected %d steps" at the end of each
# record, so require at least one such line and refuse any that projected zero steps.
ran=$(grep -c "projected [1-9][0-9]* steps" logs/sweep.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
zero=$(grep -c "projected 0 steps" logs/sweep.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "${ran:-0}" -ge 1 ] || { echo "!! no record reports 'projected N steps' with N>0: the projection was configured but never ran"; rc=1; }
[ "${zero:-0}" -eq 0 ] || { echo "!! $zero record(s) report 'projected 0 steps'"; rc=1; }


echo; echo "######## SCORING, EACH SEED ON ITS OWN. Specificity is NOT computable here (no controls)."
for arm in $ARMS; do
    echo; echo "================ $arm  UNGATED"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  CHEMISTRY + INDEPENDENT"
    scored "check_chem_validity" bash -c 'grep -A1 "intact  worst" | tail -1' -- python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" --ids data/processed/phosbench_sw2.txt --max-show 0 2>/dev/null
    scored "check_sidechain_torsions" tail -1 -- python3 -I scripts/check_sidechain_torsions.py 7cir,7dyn "runs/eval_val99/$arm" 2>&1
    scored "score_state_rmsd" sed -n '2,5p' -- python3 -I scripts/score_state_rmsd.py "runs/eval_val99/$arm" --ids data/processed/phosbench_sw2.txt 2>&1
done
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
