#!/bin/bash
# ======================================================================
# CAN A RIGID PEPTIDE-PLANE PROJECTION KEEP THE GAIN AND REMOVE WHAT AMPLIFICATION BREAKS?
#
# WHERE WE ARE (reports/RESULT_bond_projection_fixes_the_gate_not_the_backbone.md). C-N bond
# projection at w=2 passed its pre-registered gate (intact 8% -> 84%, C-N violations 69% -> 0%,
# gated post-cutoff gain 7ciq/7cir 0.15 -> 0.42 A) -- but a post-hoc geometry check, calibrated
# on the crystals (0 flags), shows omega < 150 deg in 58% of samples and CA-CA out of 3.6-4.0 A in
# 87% (unguided 2% / 32%). Bond LENGTHS were held; planarity and trans geometry were not.
# Here each peptide unit {CA(i), C(i), O(i), N(i+1), CA(i+1)} is rigidly projected onto the ideal
# planar-trans unit (Engh & Huber) whenever its fit RMSD exceeds 0.08 A (crystal units: median
# 0.040, p90 0.072), at every step with sigma <= 30. Peptide chains only (<= 30 residues).
#
# ARMS (50 samples, keyed noise, seed 20261208, the SAME as the unprojected references):
#   p0pl   w=0, plane      PROJECTION ALONE. Must not hurt vs ref5_w0 (gain, chemistry, geometry).
#   p2pl   w=2, plane      the main test.
#   p4pl   w=4, plane      stronger amplification; 7ciq/7dyn gain was largest at w=4 unprojected.
#   p2plr  w=2, plane + rigid-motion removal only      } split of the carry/rigid arm that
#   p2plc  w=2, plane + phosphate carry only           } produced O-P up to 37 A. Diagnostic.
#
# SUCCESS, written before any arm runs. For p2pl (and separately p4pl), ALL of:
#   (1) GEOMETRY. check_backbone_geometry: omega<150 deg in <= 10% of samples AND CA-CA out of
#       range in <= 40% (unguided: 2% / 32%; w=2 unprojected: 56% / 88%). Clashes and angles are
#       a baseline property of raw samples and are reported, not gated.
#   (2) CHEMISTRY. intact samples >= 60% (p2cn reached 84%), touching-bond C-N violations <= 10%.
#   (3) GAIN RETAINED. Ungated mean projection >= 0.285 (7ciq/7cir) and >= 0.261 (7ciq/7dyn).
#   (4) SPECIFICITY. |dpred| responsive/control >= 2.0.
# If (1)+(2) pass and (3) fails, the gain was carried by the twisting: an informative negative.
# The plane projection is NOT claimed to preserve chemistry unless (1) and (2) both pass.
# p0pl failing to match ref5_w0 (gain within 0.05 A, intact within 10 points) is a separate
# defect in the projection and is reported first.
# COVERAGE: 5 records, one seed; 4no2 and 5ieh are not guided (the guard refuses them).
# ======================================================================
#SBATCH -J mhc1-ppilot
#SBATCH -o logs/ppilot.%j.out
#SBATCH -e logs/ppilot.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 05:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"; cd "$REPO"
# The new tests import torch. A bare `python3` on the compute node has none (job 3676666 died
# here), so activate the same environment the eval driver uses before any test runs.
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
BIDS="7cir 7dyn 4nnx 7s7f 7s8a"
AIDS="7ciq 4nny 7s7e 7s8f"
IDFILE=data/processed/phosbench_bp5.txt
echo "peptide-plane pilot $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

python3 -I scripts/check_chem_validity.py --self-test || { echo "!! gate self-test failed"; exit 1; }
python3 -I tests/test_keyed_noise.py >/dev/null || { echo "!! keyed_noise properties fail"; exit 1; }
python3 -I tests/test_contrast_guidance.py | tail -1 | grep -q "every mutant was caught" || { echo "!! contrast_guidance tests fail"; exit 1; }
python3 -I tests/test_bond_projection.py | tail -1 | grep -q "every mutant was caught" || { echo "!! bond_projection tests fail"; exit 1; }
python3 -I tests/test_peptide_plane.py | tail -1 | grep -q "every mutant was caught" || { echo "!! peptide_plane tests fail"; exit 1; }
python3 -I tests/test_contrast_rigid_carry.py | tail -1 | grep -q "every mutant was caught" || { echo "!! contrast rigid/carry tests fail"; exit 1; }
grep -q "_ct_context" boltz-src/src/boltz/model/model.py || { echo "!! contrast patch not applied"; exit 1; }
grep -q "_bond_module" boltz-src/src/boltz/model/modules/diffusion.py || { echo "!! bond projection patch not applied"; exit 1; }
grep -q "_ct_x" boltz-src/src/boltz/model/modules/diffusion.py || { echo "!! contrast carry patch not applied"; exit 1; }
[ "$(ls $FEATS/*.pt 2>/dev/null | wc -l)" -eq 21 ] || { echo "!! need 21 feature files in $FEATS"; exit 1; }
for a in ctamp_w0 ctamp_w2 ctamp_w4; do
    for r in $BIDS; do test -f runs/eval_val99/$a/structures/$r/coords.npz || { echo "!! reference $a/$r missing"; exit 1; }; done
done

# like-for-like references: the same 5 B records + the 4 unmodified partners, from the 50-sample arms
for w in 0 2 4; do
    d="runs/eval_val99/ref5_w$w"; rm -rf "$d"; mkdir -p "$d/structures"
    for r in $BIDS; do ln -sfn "$REPO/runs/eval_val99/ctamp_w$w/structures/$r" "$d/structures/$r"; done
    for r in $AIDS; do ln -sfn "$REPO/runs/eval_val99/typing_off/structures/$r" "$d/structures/$r"; done
done

rc=0
ARMS="p0pl:0:plane:0:0 p2pl:2:plane:0:0 p4pl:4:plane:0:0 p2plr:2:plane:1:0 p2plc:2:plane:0:1"
for spec in $ARMS; do
    IFS=: read -r name W MODE RIG CAR <<< "$spec"
    arm="bp_$name"; d="runs/eval_val99/$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
    echo; echo "######## arm=$arm  w=$W  project=$MODE  rigid=$RIG carry=$CAR  sigma<=30  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 \
    BOLTZ_BOND_PROJECT="$MODE" BOLTZ_BOND_SIGMA_MAX=30 \
    BOLTZ_CONTRAST_REMOVE_RIGID="$RIG" BOLTZ_CONTRAST_CARRY="$CAR" \
    BOLTZ_CONTRAST_PAIRS="$PAIRS" BOLTZ_CONTRAST_W="$W" BOLTZ_CONTRAST_FEATS="$FEATS" \
    EVAL_CONFIG=../configs/mhc1_eval_phosbench_bp5_s50.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc=1; }
    n=$(ls "$d/structures" 2>/dev/null | wc -l)
    [ "$n" -eq 5 ] || { echo "!! $arm: $n record dirs, expected 5"; rc=1; }
    # a projection that never ran must not read as "the projection did nothing"
    nb=$(grep -c "^\[bondproj\] mode=" logs/ppilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
    echo "[bondproj] banners so far (cumulative over arms): $nb"
    echo "---- what the projection did in $arm (last projected step: C-N bonds outside the gate per sample)"
    grep "^\[bondproj\] .*projected" logs/ppilot.${SLURM_JOB_ID:-x}.out 2>/dev/null | tail -5 | cut -c1-200
    for r in $AIDS; do ln -sfn "$REPO/runs/eval_val99/typing_off/structures/$r" "$d/structures/$r"; done
done
tot=$(grep -c "^\[bondproj\] mode=" logs/ppilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$tot" -ge 25 ] || { echo "!! only $tot [bondproj] banners for 5 projected arms x 5 records: projection did not run everywhere"; rc=1; }
# Blocker 12 (audit 2026-12-14): the count above is of CONFIGURATION banners, printed
# before any step runs -- a sigma window that never opened, or an empty bond set, passed
# it. Assert EXECUTION too: the patch prints "projected %d steps" at the end of each
# record, so require at least one such line and refuse any that projected zero steps.
ran=$(grep -c "projected [1-9][0-9]* steps" logs/ppilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
zero=$(grep -c "projected 0 steps" logs/ppilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "${ran:-0}" -ge 1 ] || { echo "!! no record reports 'projected N steps' with N>0: the projection was configured but never ran"; rc=1; }
[ "${zero:-0}" -eq 0 ] || { echo "!! $zero record(s) report 'projected 0 steps'"; rc=1; }

nr=$(grep -c "^\[contrast\] extras: remove_rigid=True" logs/ppilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$nr" -ge 5 ] || { echo "!! only $nr remove_rigid banners (need 5)"; rc=1; }
nx=$(grep -c "carry=True" logs/ppilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$nx" -ge 5 ] || { echo "!! only $nx carry banners (need 5)"; rc=1; }

echo; echo "######## SCORING. References are the UNPROJECTED 50-sample arms on the same records."
for arm in ref5_w0 ref5_w2 ref5_w4 bp_p2cn bp_p0pl bp_p2pl bp_p4pl bp_p2plr bp_p2plc; do
    echo; echo "================ $arm  GATED (quoted when it has valid pairs)"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" --chem-gate 2>&1
    echo "---------------- $arm  UNGATED (always beside the gated one)"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  CHEMISTRY"
    scored "check_chem_validity" tail -3 -- python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" --ids "$IDFILE" --max-show 2 2>/dev/null
    scored "score_backbone_defect" sed -n '/^  class/,/^    exact sign test/p' -- python3 -I scripts/score_backbone_defect.py "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  BACKBONE GEOMETRY (omega, angles, CA-CA, clashes) -- records 7cir,7dyn,4nnx"
    scored "check_backbone_geometry" tail -2 -- python3 -I scripts/check_backbone_geometry.py 7cir,7dyn,4nnx "runs/eval_val99/$arm" 2>&1
done
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
