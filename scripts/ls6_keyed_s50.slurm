#!/bin/bash
# ======================================================================
# SUPERSEDED 2026-12-13 -- DO NOT SUBMIT. Run scripts/ls6_typing.slurm instead.
#
# Its `typing_off` arm is BOLTZ_KEYED_NOISE=1 + BOLTZ_ATOM_TYPING=off on the
# same 50-sample config, which is bit-for-bit the experiment `keyed_on_s50`
# below would run. Submitting both would buy one duplicated arm for ~2.2 h of
# A100. The only thing this script carries that the typing run does not is a
# 50-sample UNKEYED arm for the variance-reduction ratio -- and that ratio is
# already measured at 10 samples on job 3675718 (1.96-7.74 across pairs), which
# is the instrument's claim and does not need restating at higher n.
#
# Kept rather than deleted because it records the sample-count reasoning that
# the typing run depends on, and because deleting a script is how a reasoned
# decision becomes invisible. Asking "is this arm wasted?" is the audit
# question that caught it.
# ======================================================================
# THE SCIENTIFIC RUN: matched-noise state contrast at 50 samples/record.
#
# WHY A SEPARATE, LARGER RUN. Job 3675718 validates the keyed-noise
# INSTRUMENT (inertness, determinism, gate-is-live) and 10 samples is plenty
# for that -- those checks are about bit-identity, not statistics. It is NOT
# enough for the SCIENCE. reports/RESULT_the_defect_is_at_the_modified_bond.md
# shows ~55% of samples are chemically intact, and a paired state contrast
# needs BOTH members of a pair to pass the covalent-bond gate, so ~30% of
# sample pairs survive. At 10 samples that left 2-4 usable pairs and drove
# every sign test to p >= 0.25 BY CONSTRUCTION -- and left the headline pair
# 7ciq/7dyn with 0 of 10, unscorable. A test that cannot fail is not a test.
# 50 samples leaves ~15 valid pairs.
#
# TWO ARMS, not three. The validation run already establishes that two keyed
# replicates are bit-identical, so a second keyed replicate here would buy
# nothing. keyed_off is kept because the variance-reduction ratio -- the
# instrument's whole claim -- is only measurable against an unkeyed arm drawn
# at the same sample count.
#
# COST. Arm 1 of job 3675718 ran ~1.4 records/min on 3 A100s at 10 samples.
# 50 samples is 5x the diffusion work, so ~65 min/arm, ~2.2 h for two arms.
# 6 h is requested so a slow node cannot truncate the run; the job exits when
# done and unused time is not charged.
#
# PRE-REGISTERED READING (written before the data exists, so it cannot be
# chosen to fit it). Both the gated and ungated tables are reported, always
# together, and the gated one is the one quoted.
#   * Controls must stay quiet. If |dpred| on the control pairs is comparable
#     to the responsive pairs, any motion produced is indiscriminate and no
#     claim about reading the phosphate is available, whatever the responsive
#     pairs do.
#   * 4nny/4nnx must stay positive and large. It survived the gate at 10
#     samples (0.852, 50.2%, 3/3). If it collapses at 50, the earlier result
#     was a small-sample accident and I will say so.
#   * 7ciq/7dyn is the real test, and the first time it will have been scored
#     on structures that are molecules. mean proj ~ 0 with a tight SE means
#     the phosphate does not enter the conformational decision at all. Small
#     but reliably positive means it does, weakly, and amplifying it at
#     inference becomes the obvious intervention.
# ======================================================================
#SBATCH -J mhc1-keyed-s50
#SBATCH -o logs/keyeds50.%j.out
#SBATCH -e logs/keyeds50.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 06:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"

echo "=============================================================="
echo " keyed-noise state contrast, 50 samples   $(date)"
echo " host: $(hostname)   job: ${SLURM_JOB_ID:-none}"
echo "=============================================================="

if [ ! -f src/keyed_noise.py ]; then
    echo "!! src/keyed_noise.py is missing; the patch would refuse at runtime."
    exit 1
fi
python3 -I tests/test_keyed_noise.py || {
    echo "!! keyed_noise unit properties do not hold on this machine; refusing to"
    echo "!! spend GPU time on a field whose own tests fail."
    exit 1
}
# The validity gate is about to decide which samples count, so its own
# self-test runs BEFORE the GPU work, not after. A gate that cannot
# distinguish good geometry from bad would silently pass everything.
python3 -I scripts/check_chem_validity.py --self-test || {
    echo "!! the chemical-validity gate failed its own self-test; refusing to run,"
    echo "!! because the scoring would then be unable to reject anything."
    exit 1
}

rc_all=0
for arm in keyed_off_s50 keyed_on_s50; do
    case "$arm" in
        keyed_off_s50) export BOLTZ_KEYED_NOISE=0 ;;
        *)             export BOLTZ_KEYED_NOISE=1 ;;
    esac
    echo
    echo "######## arm=$arm  BOLTZ_KEYED_NOISE=$BOLTZ_KEYED_NOISE  $(date +%H:%M:%S)"
    # Identical to the validation run except the config's sample count. Seed is
    # stated rather than defaulted: a number quoted beside a seed must come from
    # a stamped seed, not from "the default probably produced this".
    EVAL_CONFIG=../configs/mhc1_eval_phosbench21_s50.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all \
    BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc_all=1; }
done

echo
echo "######## arms finished, rc=$rc_all  $(date)"
for arm in keyed_off_s50 keyed_on_s50; do
    d="runs/eval_val99/$arm/structures"
    n=$(ls "$d" 2>/dev/null | wc -l)
    echo "  $arm: $n record dirs"
    # "COMPLETED" does not mean it did the work.
    [ "$n" -eq 21 ] || { echo "  !! expected 21 records in $arm"; rc_all=1; }
    # Nor does a record dir mean 50 samples landed in it.
    nsamp=$(python3 -I -c "
import glob,sys,numpy as np
ns={len(np.load(f)['pred']) for f in glob.glob('$d/*/coords.npz')}
print(sorted(ns))" 2>/dev/null)
    echo "    sample counts present: $nsamp"
done

echo
echo "######## chemical validity, per arm"
for arm in keyed_off_s50 keyed_on_s50; do
    python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" \
        --max-show 4 2>/dev/null | tail -4
done

echo
echo "######## backbone defect localisation (keyed_on_s50)"
python3 -I scripts/score_backbone_defect.py runs/eval_val99/keyed_on_s50 \
    2>/dev/null | tail -30

echo
echo "######## state contrast -- ALL samples"
python3 -I scripts/score_state_contrast.py runs/eval_val99/keyed_on_s50 || rc_all=1

echo
echo "######## state contrast -- CHEMICALLY VALID samples only (the quoted one)"
python3 -I scripts/score_state_contrast.py runs/eval_val99/keyed_on_s50 \
    --chem-gate || rc_all=1

echo
echo "######## unkeyed comparison -- valid samples only"
python3 -I scripts/score_state_contrast.py runs/eval_val99/keyed_off_s50 \
    --chem-gate || rc_all=1

echo
echo "######## done rc=$rc_all  $(date)"
exit "$rc_all"
