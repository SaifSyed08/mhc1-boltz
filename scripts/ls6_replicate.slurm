#!/bin/bash
# ======================================================================
# REPLICATION: the same arm at new keyed-noise seeds, both states treated alike.
#
# WHAT THIS IS FOR. Every guidance number in this project comes from ONE keyed-noise seed
# (20261208). A seed fixes the whole 50-sample ensemble of BOTH members of every pair, so it is
# not a nuisance parameter that averages out -- it is a single draw, and the honest test of a
# result is whether it reappears at other draws. This script repeats one arm at further seeds and
# reports each seed SEPARATELY. Pooling the seeds would hide exactly the thing being tested.
#
# TWO DESIGN CHANGES FROM THE PILOTS, both answering the adversarial audit:
#  1. THE PARTNERS ARE REGENERATED AT EACH SEED. The pilots symlinked partners from `typing_off`,
#     produced at seed 20261208; reusing them at a new seed would compare a new B ensemble against
#     an old A ensemble and silently break the matched noise the whole statistic rests on. So each
#     seed runs a partner arm (4 unmodified records) before its guided arms.
#  2. THE PARTNER ARM IS UNPROJECTED, exactly as in the pilot being replicated. Projecting both
#     states would be a better design (the audit showed the validity gate selects almost entirely
#     on the partner's unprojected failures) -- but changing it here would make this a new
#     experiment rather than a replication. It is filed as its own follow-up instead.
# Each seed also carries its own w=0 guided arm, so no number here depends on the original seed.
#
# USAGE (every variable is required; there are no defaults, because a default seed or strength is
# exactly the kind of silent input this project has been bitten by):
#   sbatch --export=ALL,REP_W=2,REP_MODE=resid,REP_SEEDS="20261215 20261216",REP_TAG=rep_resid_w2 \
#          scripts/ls6_replicate.slurm
# ======================================================================
#SBATCH -J mhc1-replic
#SBATCH -o logs/replic.%j.out
#SBATCH -e logs/replic.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 08:00:00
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
PAIRS="7cir:7ciq,7dyn:7ciq,4nnx:4nny,7s7f:7s7e,7s8a:7s8f"
IDFILE=data/processed/phosbench_bp5.txt

for v in REP_W REP_MODE REP_SEEDS REP_TAG; do
    [ -n "${!v:-}" ] || { echo "!! $v must be set (--export=ALL,$v=...)"; exit 1; }
done
echo "replication $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"
echo "  w=$REP_W  mode=$REP_MODE  seeds=$REP_SEEDS  tag=$REP_TAG"

python3 -I scripts/check_chem_validity.py --self-test || { echo "!! gate self-test failed"; exit 1; }
for t in keyed_noise contrast_guidance bond_projection peptide_plane residue_projection contrast_rigid_carry; do
    python3 -I tests/test_$t.py | tail -1 | grep -q "every mutant was caught" \
        || { echo "!! tests/test_$t.py fails"; exit 1; }
done
grep -q "_ct_context" boltz-src/src/boltz/model/model.py || { echo "!! contrast patch not applied"; exit 1; }
grep -q "_bond_module" boltz-src/src/boltz/model/modules/diffusion.py || { echo "!! bond projection patch not applied"; exit 1; }
[ "$(ls $FEATS/*.pt 2>/dev/null | wc -l)" -eq 21 ] || { echo "!! need 21 feature files in $FEATS"; exit 1; }
python3 -I scripts/check_ref_conformer.py "$FEATS" runs/eval_val99/ref5_w0 "7cir,7dyn,4nnx,7s7f,7s8a" 0.10 0.22 \
    || { echo "!! reference-conformer pre-flight failed"; exit 1; }

rc=0
ARMS=""
for SEED in $REP_SEEDS; do
    # --- partners first, unprojected, at THIS seed -------------------------------------------
    parm="${REP_TAG}_s${SEED}_partners"; pd="runs/eval_val99/$parm"
    [ -e "$pd" ] && mv "$pd" "${pd}_stale_$(date +%s)"
    echo; echo "######## arm=$parm  seed=$SEED  partners, unprojected, unguided  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 BOLTZ_BOND_PROJECT=off     EVAL_CONFIG=../configs/mhc1_eval_phosbench_bp4a_s50.yaml     EVAL_CKPTS="$parm:data/assets/boltz1_conf.ckpt"     STRUCTURE_DUMP_IDS=all BOLTZ_SEED="$SEED"     BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}"         bash scripts/ls6_eval_val99.slurm || { echo "!! $parm failed"; rc=1; }
    np=$(ls "$pd/structures" 2>/dev/null | wc -l)
    [ "$np" -eq 4 ] || { echo "!! $parm: $np record dirs, expected 4"; rc=1; }

    for W in 0 "$REP_W"; do
        arm="${REP_TAG}_s${SEED}_w${W}"
        [ "$W" = "0" ] && arm="${REP_TAG}_s${SEED}_w0"
        d="runs/eval_val99/$arm"
        [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
        echo; echo "######## arm=$arm  seed=$SEED  w=$W  project=$REP_MODE  $(date +%H:%M:%S)"
        BOLTZ_KEYED_NOISE=1 \
        BOLTZ_BOND_PROJECT="$REP_MODE" BOLTZ_BOND_SIGMA_MAX=30 \
        BOLTZ_CONTRAST_PAIRS="$PAIRS" BOLTZ_CONTRAST_W="$W" BOLTZ_CONTRAST_FEATS="$FEATS" \
        EVAL_CONFIG=../configs/mhc1_eval_phosbench_bp5_s50.yaml \
        EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
        STRUCTURE_DUMP_IDS=all BOLTZ_SEED="$SEED" \
        BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
            bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc=1; }
        n=$(ls "$d/structures" 2>/dev/null | wc -l)
        [ "$n" -eq 5 ] || { echo "!! $arm: $n record dirs, expected 5"; rc=1; }
        # partners from THIS seed's partner arm, never from typing_off
        for r in 7ciq 4nny 7s7e 7s8f; do ln -sfn "$REPO/$pd/structures/$r" "$d/structures/$r"; done
        ARMS="$ARMS $arm"
    done
done
# the projection must have run on EVERY record of every arm, partners included
tot=$(grep -c "^\[bondproj\] mode=$REP_MODE" logs/replic.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
nseeds=$(echo $REP_SEEDS | wc -w)
need=$(( nseeds * 2 * 5 ))
[ "$tot" -ge "$need" ] || { echo "!! only $tot [bondproj] mode=$REP_MODE banners, expected >= $need"; rc=1; }
# Blocker 12 (audit 2026-12-14): the count above is of CONFIGURATION banners, printed
# before any step runs -- a sigma window that never opened, or an empty bond set, passed
# it. Assert EXECUTION too: the patch prints "projected %d steps" at the end of each
# record, so require at least one such line and refuse any that projected zero steps.
ran=$(grep -c "projected [1-9][0-9]* steps" logs/replic.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
zero=$(grep -c "projected 0 steps" logs/replic.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "${ran:-0}" -ge 1 ] || { echo "!! no record reports 'projected N steps' with N>0: the projection was configured but never ran"; rc=1; }
[ "${zero:-0}" -eq 0 ] || { echo "!! $zero record(s) report 'projected 0 steps'"; rc=1; }

nx=$(grep -c "remove_rigid=True\|carry=True" logs/replic.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$nx" -eq 0 ] || { echo "!! $nx arms ran with rigid/carry extras; none should"; rc=1; }

echo; echo "######## SCORING, EACH SEED ON ITS OWN. Never pool seeds: agreement across them is the claim."
for arm in $ARMS; do
    echo; echo "================ $arm  UNGATED (primary; the gate is symmetric here but still selective)"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  GATED"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" --chem-gate 2>&1
    echo "---------------- $arm  CHEMISTRY (band checks: PASS BY CONSTRUCTION in a projected arm)"
    scored "check_chem_validity" bash -c 'grep -A1 "intact  worst" | tail -1' -- python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" --ids "$IDFILE" --max-show 0 2>/dev/null
    scored "check_residue_bonds" tail -1 -- python3 -I scripts/check_residue_bonds.py 7cir,7dyn,4nnx "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  INDEPENDENT: geometry, torsions, accuracy"
    scored "check_backbone_geometry" tail -1 -- python3 -I scripts/check_backbone_geometry.py 7cir,7dyn,4nnx "runs/eval_val99/$arm" 2>&1
    scored "check_sidechain_torsions" tail -1 -- python3 -I scripts/check_sidechain_torsions.py 7cir,7dyn,4nnx "runs/eval_val99/$arm" 2>&1
    scored "score_state_rmsd" sed -n '2,11p' -- python3 -I scripts/score_state_rmsd.py "runs/eval_val99/$arm" --ids "$IDFILE" 2>&1
done
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
