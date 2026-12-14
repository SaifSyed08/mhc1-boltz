#!/bin/bash
# ======================================================================
# CAN THE CONFORMATIONAL GAIN SURVIVE EXPLICIT COVALENT-BOND ENFORCEMENT?
#
# WHERE WE ARE. Full contrast amplification (w=2) roughly tripled post-cutoff recovery
# (7ciq/7cir mean projection 0.131 -> 0.438 A, 7ciq/7dyn 0.200 -> 0.321) and cut chemically
# intact samples from 36% to 8%. A high-sigma window kept the chemistry and lost the gain.
# Boltz's own potentials do not enforce the inter-residue peptide bond (the ledger records
# potentials-ON rescuing the phosphoester but not the backbone). So: keep full amplification
# and project the denoised prediction onto the covalent bands at every step with
# sigma <= 30 (the regime where the gain AND the damage arise).
#
# A SECOND HYPOTHESIS (from Saif, checked against the code and the logs before building):
# guidance moves shared atoms and leaves the unshared phosphate atoms behind (O-P stretched by
# w * 0.49 A median, 1.8 A p90), and amplifies raw differences of which ~87% at sigma >= 30 is
# rigid motion. Both are real. But the failing bonds in the amplified arms are overwhelmingly
# C-N (w=2: 159 C-N-only + 28 both vs 2 O-P-only of 200), and the unguided w=0 arm already
# breaks C-N in 69% of these records' samples. PREDICTION, written before the data: p2rc
# (rigid removal + carry, no projection) will cut O-P failures and leave intact samples <= 20%;
# only projection will move the C-N rate.
#
# ARMS (50 samples, keyed noise, seed 20261208 -- the SAME as the unprojected references,
# so arm differences are the projection and nothing else; noise is matched only at equal
# sample count, which is why this is 50 and not fewer):
#   p0cn  w=0, C-N projection   PROJECTION ALONE. Must not hurt: recovery and chemistry
#                               vs the unprojected w=0 reference.
#   p2cn  w=2, C-N projection   projection only.
#   p2rc  w=2, rigid removal + phosphate carry, NO projection   the bond-preserving,
#                               rigid-corrected guidance on its own.
#   p2all w=2, rigid + carry + C-N projection   everything.
#   p2bb  w=2, C-N + N-CA + CA-C projection   do the neighbouring bonds matter?
# References (already computed, restricted here to the same records): ctamp_w0, w2, w4.
#
# SUCCESS, written before any arm runs. For any of p2cn, p2all or p2bb, ALL of:
#   (1) CHEMISTRY. The touching-bond C-N violation rate (score_backbone_defect) is <= 10%
#       (the unprojected w=0 rate is ~30%), AND intact samples are >= 30% of the arm.
#       The intact count also includes phosphoester O-P, which this does not enforce, so
#       a failure on intact alone is reported with the C-N rate beside it, not hidden.
#   (2) GAIN RETAINED. Mean signed projection, ungated, at or above the midpoint between
#       the unprojected w=0 and w=2 arms on BOTH post-cutoff responsive pairs:
#       7ciq/7cir >= 0.285 and 7ciq/7dyn >= 0.261 (A).
#   (3) SPECIFICITY. |dpred| responsive/control >= 2.0 (controls 7s7f, 7s8a).
# If chemistry is fixed (1) and the gain is gone (2), the gain was carried by broken
# geometry -- an informative negative, not a technical one. Either way no recovery claim
# is made from the ungated numbers alone: the GATED table is quoted whenever it has enough
# valid pairs, and its kept counts are printed beside every row.
#
# COVERAGE. 4no2 and 5ieh are not guided (the guard refuses them). Only 7s7f and 7s8a are carried
# as controls here; 3fqx and 7rzj are left out for cost.
# ======================================================================
#SBATCH -J mhc1-bpilot
#SBATCH -o logs/bpilot.%j.out
#SBATCH -e logs/bpilot.%j.err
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
echo "bond-projection pilot $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

python3 -I scripts/check_chem_validity.py --self-test || { echo "!! gate self-test failed"; exit 1; }
python3 -I tests/test_keyed_noise.py >/dev/null || { echo "!! keyed_noise properties fail"; exit 1; }
python3 -I tests/test_contrast_guidance.py | tail -1 | grep -q "every mutant was caught" || { echo "!! contrast_guidance tests fail"; exit 1; }
python3 -I tests/test_bond_projection.py | tail -1 | grep -q "every mutant was caught" || { echo "!! bond_projection tests fail"; exit 1; }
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
ARMS="p0cn:0:cn:0 p2cn:2:cn:0 p2rc:2:off:1 p2all:2:cn:1 p2bb:2:bb:0"
for spec in $ARMS; do
    IFS=: read -r name W MODE RC <<< "$spec"
    arm="bp_$name"; d="runs/eval_val99/$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
    echo; echo "######## arm=$arm  w=$W  project=$MODE  rigid+carry=$RC  sigma<=30  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 \
    BOLTZ_BOND_PROJECT="$MODE" BOLTZ_BOND_SIGMA_MAX=30 \
    BOLTZ_CONTRAST_REMOVE_RIGID="$RC" BOLTZ_CONTRAST_CARRY="$RC" \
    BOLTZ_CONTRAST_PAIRS="$PAIRS" BOLTZ_CONTRAST_W="$W" BOLTZ_CONTRAST_FEATS="$FEATS" \
    EVAL_CONFIG=../configs/mhc1_eval_phosbench_bp5_s50.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc=1; }
    n=$(ls "$d/structures" 2>/dev/null | wc -l)
    [ "$n" -eq 5 ] || { echo "!! $arm: $n record dirs, expected 5"; rc=1; }
    # a projection that never ran must not read as "the projection did nothing"
    nb=$(grep -c "^\[bondproj\] mode=" logs/bpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
    echo "[bondproj] banners so far (cumulative over arms): $nb"
    echo "---- what the projection did in $arm (last projected step: C-N bonds outside the gate per sample)"
    grep "^\[bondproj\] .*projected" logs/bpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null | tail -5 | cut -c1-200
    for r in $AIDS; do ln -sfn "$REPO/runs/eval_val99/typing_off/structures/$r" "$d/structures/$r"; done
done
tot=$(grep -c "^\[bondproj\] mode=" logs/bpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$tot" -ge 16 ] || { echo "!! only $tot [bondproj] banners for 4 projected arms x 5 records: projection did not run everywhere"; rc=1; }
nx=$(grep -c "^\[contrast\] extras: remove_rigid=True carry=True" logs/bpilot.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$nx" -ge 10 ] || { echo "!! only $nx rigid+carry banners for 2 arms x 5 records: the extras did not run"; rc=1; }

echo; echo "######## SCORING. References are the UNPROJECTED 50-sample arms on the same records."
for arm in ref5_w0 ref5_w2 ref5_w4 bp_p0cn bp_p2cn bp_p2rc bp_p2all bp_p2bb; do
    echo; echo "================ $arm  GATED (quoted when it has valid pairs)"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" --chem-gate 2>&1
    echo "---------------- $arm  UNGATED (always beside the gated one)"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  CHEMISTRY"
    scored "check_chem_validity" tail -3 -- python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" --ids "$IDFILE" --max-show 2 2>/dev/null
    scored "score_backbone_defect" sed -n '/^  class/,/^    exact sign test/p' -- python3 -I scripts/score_backbone_defect.py "runs/eval_val99/$arm" 2>&1
done
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
