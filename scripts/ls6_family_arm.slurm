#!/bin/bash
# ======================================================================
# A SECOND PEPTIDE FAMILY: GLLGSPVRA (3fqt -> 3fqu), same configuration, nothing tuned.
#
# WHY THIS AND NOT MORE RECORDS OF THE SAME FAMILY. Both post-cutoff responsive pairs in the
# benchmark are the SAME peptide (RRFSRSPIRR: 7ciq/7cir and 7ciq/7dyn), so every recovery number
# this project has is one sequence seen twice. 3fqt/3fqu is a different peptide with a real
# phospho-induced displacement (0.755 A, classed marginal) and matched chain composition, so it is
# the cheapest genuinely independent test of whether the mechanism is about phosphorylation or
# about one peptide.
#
# THE LIMIT, STATED UP FRONT: 3fqt/3fqu was released 2009-03-03, i.e. it is TRAINING data for
# Boltz-1. A result here tests generalisation across SEQUENCE, and cannot re-establish the
# post-cutoff claim. The benchmark contains no second post-cutoff responsive family; 4no0/4no2
# would be a third sequence but its partner carries an extra 192-residue chain that the shared-atom
# guard correctly refuses (reports/PLAN_replication.md).
#
# Configuration is copied from bp_r2 with NOTHING changed: resid projection, sigma <= 30, w = 0 and
# 2, 50 samples, seed 20261208, partner taken from `typing_off` exactly as the pilot did (which is
# the same seed, so the keyed noise matches). No band width, window or strength is re-chosen here;
# that is what makes this a replication rather than a search.
# ======================================================================
#SBATCH -J mhc1-fam1
#SBATCH -o logs/fam1.%j.out
#SBATCH -e logs/fam1.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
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
echo "family arm $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"
python3 -I scripts/check_chem_validity.py --self-test || { echo "!! gate self-test failed"; exit 1; }
for t in keyed_noise contrast_guidance bond_projection peptide_plane residue_projection; do
    python3 -I tests/test_$t.py | tail -1 | grep -q "every mutant was caught" \
        || { echo "!! tests/test_$t.py fails"; exit 1; }
done
test -f runs/eval_val99/typing_off/structures/3fqt/coords.npz || { echo "!! partner 3fqt dump missing"; exit 1; }
python3 -I scripts/check_ref_conformer.py "$FEATS" runs/eval_val99/typing_off "3fqu" 0.10 0.22 \
    || { echo "!! reference-conformer pre-flight failed for 3fqu"; exit 1; }

rc=0
for W in 0 2; do
    arm="fam1_w$W"; d="runs/eval_val99/$arm"
    [ -e "$d" ] && mv "$d" "${d}_stale_$(date +%s)"
    echo; echo "######## arm=$arm  w=$W  project=resid  sigma<=30  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 \
    BOLTZ_BOND_PROJECT=resid BOLTZ_BOND_SIGMA_MAX=30 \
    BOLTZ_CONTRAST_PAIRS="3fqu:3fqt" BOLTZ_CONTRAST_W="$W" BOLTZ_CONTRAST_FEATS="$FEATS" \
    EVAL_CONFIG=../configs/mhc1_eval_phosbench_fam1_s50.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc=1; }
    [ -f "$d/structures/3fqu/coords.npz" ] || { echo "!! $arm: 3fqu dump missing"; rc=1; }
    ln -sfn "$REPO/runs/eval_val99/typing_off/structures/3fqt" "$d/structures/3fqt"
done
tot=$(grep -c "^\[bondproj\] mode=resid" logs/fam1.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "$tot" -ge 2 ] || { echo "!! only $tot resid banners, expected >= 2"; rc=1; }
# Blocker 12 (audit 2026-12-14): the count above is of CONFIGURATION banners, printed
# before any step runs -- a sigma window that never opened, or an empty bond set, passed
# it. Assert EXECUTION too: the patch prints "projected %d steps" at the end of each
# record, so require at least one such line and refuse any that projected zero steps.
ran=$(grep -c "projected [1-9][0-9]* steps" logs/fam1.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
zero=$(grep -c "projected 0 steps" logs/fam1.${SLURM_JOB_ID:-x}.out 2>/dev/null || true)
[ "${ran:-0}" -ge 1 ] || { echo "!! no record reports 'projected N steps' with N>0: the projection was configured but never ran"; rc=1; }
[ "${zero:-0}" -eq 0 ] || { echo "!! $zero record(s) report 'projected 0 steps'"; rc=1; }

grep -q "guided against" logs/fam1.${SLURM_JOB_ID:-x}.out || { echo "!! 3fqu was never guided"; rc=1; }

echo; echo "######## SCORING"
for arm in fam1_w0 fam1_w2; do
    echo; echo "================ $arm  UNGATED"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  GATED"
    scored "score_state_contrast" sed -n '/^RESPONSIVE/,/^PER-POSITION/p' -- python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" --chem-gate 2>&1
    echo "---------------- $arm  CHEMISTRY (band checks pass by construction)"
    scored "check_chem_validity" bash -c 'grep -A1 "intact  worst" | tail -1' -- python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" --ids data/processed/phosbench_fam1.txt --max-show 0 2>/dev/null
    scored "check_residue_bonds" tail -1 -- python3 -I scripts/check_residue_bonds.py 3fqu "runs/eval_val99/$arm" 2>&1
    echo "---------------- $arm  INDEPENDENT: geometry, torsions, accuracy"
    scored "check_backbone_geometry" tail -1 -- python3 -I scripts/check_backbone_geometry.py 3fqu "runs/eval_val99/$arm" 2>&1
    scored "check_sidechain_torsions" tail -1 -- python3 -I scripts/check_sidechain_torsions.py 3fqu "runs/eval_val99/$arm" 2>&1
    scored "score_state_rmsd" sed -n '2,5p' -- python3 -I scripts/score_state_rmsd.py "runs/eval_val99/$arm" --ids data/processed/phosbench_fam1.txt 2>&1
done
echo; echo "######## done rc=$rc  $(date)"
exit "$rc"
