#!/bin/bash
# ======================================================================
# WHOLE MODIFIED-RESIDUE PROJECTION (bonds + angles, torsions free) AT w = 0, 2, 4
#
# WHERE WE ARE. The rigid peptide-plane projection kept the amplified post-cutoff gain and removed
# the backbone damage (omega<150 deg and CA-CA out of range both 0% of samples, gain 0.396/0.410 A
# at w=2; RESULT_peptide_plane_projection.md). The adversarial audit and the residue-wide check
# then showed the SIDE CHAIN still broken: CA-CB outside 1.30-1.80 A in 58% of w=2+plane samples,
# CB-OG in 12%. Nothing enforced them.
#
# WHAT IS NEW. Inside each residue of a peptide chain, every 1-2 pair (a bond) and every 1-3 pair
# (a bond angle) is held near the distance in the model's OWN reference conformer (ref_pos), with
# flat-bottom bands of +-0.10 / +-0.22 A -- at or beyond the p99 of real intra-residue variation
# measured over 104 residues of 11 deposited structures (scripts/xtal_bond_spread.py). 1-4 pairs
# and beyond are NOT constrained, so chi1/chi2/chi3 keep full freedom (tests/test_residue_projection
# .py asserts a different rotamer comes back bit-identical). Nothing crystal-derived enters: the
# target is an input feature, available at inference for any record.
#
# ARMS (50 samples, keyed noise, seed 20261208 -- the same noise as every reference arm):
#   r0   w=0, resid    projection alone: must not change the unguided result.
#   r2   w=2, resid    the main test.
#   r4   w=4, resid    stronger amplification (7ciq/7dyn peaked at w=4 unprojected).
# References already on disk: ref5_w0 / ref5_w2 / ref5_w4 (unprojected) and bp_p2pl (plane only).
#
# SUCCESS, written before any arm runs. The band-based checks (residue bonds, C-N) PASS BY
# CONSTRUCTION and are reported but prove nothing. The criteria are the things the projection does
# not set. For r2 (and separately r4), ALL of:
#   (1) ACCURACY, the original brief's "without sacrificing structural accuracy": per-state peptide
#       CA RMSD to each record's own crystal (score_state_rmsd.py, superposed on the groove only)
#       must not exceed the unguided ref5_w0 value by more than 0.30 A on any B record.
#   (2) GAIN: ungated mean projection >= 0.285 A (7ciq/7cir) and >= 0.261 A (7ciq/7dyn) -- the same
#       midpoint bars used for every arm since the amplification run.
#   (3) SPECIFICITY: |dpred| responsive/control >= 2.0.
#   (4) TORSIONAL FREEDOM SURVIVES IN THE RUN, not just the unit test: chi1 circular spread at the
#       modified residue >= 0.8x the unguided ref5_w0 spread, and the staggered-well share not
#       below ref5_w0's. A collapse would mean the projection is inventing rotamers.
#   (5) NO NEW CLASHES: the clash rate (check_backbone_geometry, a quantity no band sets) must not
#       exceed ref5_w0's by more than 5 points.
#   r0 must reproduce ref5_w0's gain within 0.05 A; if it does not, that is a defect in the
#   projection and is reported before anything else.
# If (1)-(3) hold, the next step is replication across seeds and independent peptide families
# BEFORE any further tuning -- not more arms on these five records.
# COVERAGE: 5 records, one seed. 4no2 and 5ieh are not guided (the guard refuses them).
# ======================================================================
#SBATCH -J mhc1-rpilot
#SBATCH -o logs/rpilot.%j.out
#SBATCH -e logs/rpilot.%j.err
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
# target:reference. The 7ciq-referenced entries are kept as the default so every past run
# reproduces, but 7CIQ is monoclinic, grown 14 K colder, and its peptide is lattice-clamped
# at 5 of 10 residues including the phosphosite, while 7CIR and 7DYN share a space group, a
# growth temperature and a lattice-free peptide (AUDIT_zhao_crystal_packing_and_conditions.md).
# RESID_PAIRS=7dyn:7cir guides against the controlled reference instead.
PAIRS="${RESID_PAIRS:-7cir:7ciq,7dyn:7ciq,4nnx:4nny,7s7f:7s7e,7s8a:7s8f}"
BIDS="7cir 7dyn 4nnx 7s7f 7s8a"
AIDS="7ciq 4nny 7s7e 7s8f"
IDFILE=data/processed/phosbench_bp5.txt
echo "whole-residue pilot $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

python3 -I scripts/check_chem_validity.py --self-test || { echo "!! gate self-test failed"; exit 1; }
python3 -I tests/test_keyed_noise.py >/dev/null || { echo "!! keyed_noise properties fail"; exit 1; }
python3 -I tests/test_contrast_guidance.py | tail -1 | grep -q "every mutant was caught" || { echo "!! contrast_guidance tests fail"; exit 1; }
python3 -I tests/test_bond_projection.py | tail -1 | grep -q "every mutant was caught" || { echo "!! bond_projection tests fail"; exit 1; }
python3 -I tests/test_peptide_plane.py | tail -1 | grep -q "every mutant was caught" || { echo "!! peptide_plane tests fail"; exit 1; }
python3 -I tests/test_residue_projection.py | tail -1 | grep -q "every mutant was caught" || { echo "!! residue_projection tests fail"; exit 1; }
python3 -I tests/test_contrast_rigid_carry.py | tail -1 | grep -q "every mutant was caught" || { echo "!! contrast rigid/carry tests fail"; exit 1; }
grep -q "_ct_context" boltz-src/src/boltz/model/model.py || { echo "!! contrast patch not applied"; exit 1; }
grep -q "_bond_module" boltz-src/src/boltz/model/modules/diffusion.py || { echo "!! bond projection patch not applied"; exit 1; }
grep -q "_ct_x" boltz-src/src/boltz/model/modules/diffusion.py || { echo "!! contrast carry patch not applied"; exit 1; }
[ "$(ls $FEATS/*.pt 2>/dev/null | wc -l)" -eq 21 ] || { echo "!! need 21 feature files in $FEATS"; exit 1; }
for a in ctamp_w0 ctamp_w2 ctamp_w4; do
    for r in $BIDS; do test -f runs/eval_val99/$a/structures/$r/coords.npz || { echo "!! reference $a/$r missing"; exit 1; }; done
done

echo; echo "######## PRE-FLIGHT: is the reference conformer a sane projection target?"
python3 -I scripts/check_ref_conformer.py "$FEATS" runs/eval_val99/ref5_w0 "7cir,7dyn,4nnx,7s7f,7s8a" 0.10 0.22 \
    || { echo "!! reference-conformer pre-flight failed: refusing to project onto it"; exit 1; }

# like-for-like references: the same 5 B records + the 4 unmodified partners, from the 50-sample arms
for w in 0 2 4; do
    d="runs/eval_val99/ref5_w$w"; rm -rf "$d"; mkdir -p "$d/structures"
    for r in $BIDS; do ln -sfn "$REPO/runs/eval_val99/ctamp_w$w/structures/$r" "$d/structures/$r"; done
    for r in $AIDS; do ln -sfn "$REPO/runs/eval_val99/typing_off/structures/$r" "$d/structures/$r"; done
done

rc=0
ARMS="${RESID_ARMS:-r0:0:resid:0:0 r2:2:resid:0:0 r4:4:resid:0:0}"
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
    nb=$(grep -c "^\[bondproj\] mode=" logs/rpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
    echo "[bondproj] banners so far (cumulative over arms): $nb"
    echo "---- what the projection did in $arm (last projected step: C-N bonds outside the gate per sample)"
    grep "^\[bondproj\] .*projected" logs/rpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null | tail -5 | cut -c1-200
    for r in $AIDS; do ln -sfn "$REPO/runs/eval_val99/typing_off/structures/$r" "$d/structures/$r"; done
done
tot=$(grep -c "^\[bondproj\] mode=" logs/rpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$tot" -ge 15 ] || { echo "!! only $tot [bondproj] banners for 3 projected arms x 5 records: projection did not run everywhere"; rc=1; }
nx=$(grep -c "remove_rigid=True\|carry=True" logs/rpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$nx" -eq 0 ] || { echo "!! $nx arms ran with rigid/carry extras; no arm here should"; rc=1; }
grep -q "mode=resid" logs/rpilot.${SLURM_JOB_ID:-x}.out || { echo "!! no [bondproj] mode=resid banner: the new mode never ran"; rc=1; }
# Blocker 12 (audit 2026-12-14): the count above is of CONFIGURATION banners, printed
# before any step runs -- a sigma window that never opened, or an empty bond set, passed
# it. Assert EXECUTION too: the patch prints "projected %d steps" at the end of each
# record, so require at least one such line and refuse any that projected zero steps.
ran=$(grep -c "projected [1-9][0-9]* steps" logs/rpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
zero=$(grep -c "projected 0 steps" logs/rpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "${ran:-0}" -ge 1 ] || { echo "!! no record reports 'projected N steps' with N>0: the projection was configured but never ran"; rc=1; }
[ "${zero:-0}" -eq 0 ] || { echo "!! $zero record(s) report 'projected 0 steps'"; rc=1; }


echo; echo "######## SCORING. References are the UNPROJECTED 50-sample arms on the same records."
for arm in ref5_w0 ref5_w2 ref5_w4 bp_p2pl bp_r0 bp_r2 bp_r4; do
    echo; echo "================ $arm  GATED (quoted when it has valid pairs)"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" --chem-gate 2>&1
    echo "---------------- $arm  UNGATED (always beside the gated one)"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  CHEMISTRY"
    scored "check_chem_validity" tail -3 -- python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" --ids "$IDFILE" --max-show 2 2>/dev/null
    scored "score_backbone_defect" sed -n '/^  class/,/^    exact sign test/p' -- python3 -I scripts/score_backbone_defect.py "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  BACKBONE GEOMETRY (omega, angles, CA-CA, clashes) -- records 7cir,7dyn,4nnx"
    scored "check_backbone_geometry" tail -2 -- python3 -I scripts/check_backbone_geometry.py 7cir,7dyn,4nnx "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  RESIDUE BONDS (PASSES BY CONSTRUCTION in the resid arms)"
    scored "check_residue_bonds" tail -2 -- python3 -I scripts/check_residue_bonds.py 7cir,7dyn,4nnx "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  SIDE-CHAIN TORSIONS (independent: never constrained)"
    scored "check_sidechain_torsions" tail -2 -- python3 -I scripts/check_sidechain_torsions.py 7cir,7dyn,4nnx "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  PER-STATE RMSD TO OWN CRYSTAL (independent)"
    scored "score_state_rmsd" sed -n '2,8p' -- python3 -I scripts/score_state_rmsd.py "runs/eval_val99/$arm" --ids "$IDFILE" 2>&1
done
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
