#!/bin/bash
#----------------------------------------------------------------------------
# The decisive subset, in the short queue, while the full 21-record validation
# (job 3675718) waits for gpu-a100. Six records, three pairs, chosen so the job
# can answer the central question on its own:
#
#   7ciq / 7dyn   the target. Crystals differ by 2.314 A; the unkeyed run
#                 recovers 0.4% of that displacement (proj 0.010 A, 6/10, p=0.75).
#   7rzd / 7rzj   a NO-REARRANGEMENT control. Crystals agree to 0.084 A, so a
#                 fix that moves this peptide is manufacturing motion.
#   4nny / 4nnx   the positive control -- the one pair that already works
#                 (proj 0.872 A, 10/10, p=0.0020, 51% recovered). If keyed noise
#                 is sound, this pair must still work under it. A method that
#                 breaks the one case that was right is refuted by that alone.
#
# Three arms, ONE node so bit-identity is not confounded by a different GPU:
#   keyed_off_fast    inertness, against runs/eval_val99/pb_off on these records
#   keyed_on_fast_r1  the measurement
#   keyed_on_fast_r2  determinism, bit-identical to r1
#
# Separate file rather than parametrising ls6_keyed_validate.slurm, because
# SLURM reads that script when the queued job launches and editing it now would
# change what job 3675718 runs.
#----------------------------------------------------------------------------

#SBATCH -J mhc1-keyed-fast
#SBATCH -o logs/keyedfast.%j.out
#SBATCH -e logs/keyedfast.%j.err
#SBATCH -p gpu-a100-dev
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"

echo "=============================================================="
echo " keyed-noise FAST subset   $(date)"
echo " host: $(hostname)   job: ${SLURM_JOB_ID:-none}"
echo " ids: $(tr '\n' ' ' < data/processed/phosbench_fast.txt)"
echo "=============================================================="

python3 -I tests/test_keyed_noise.py || {
    echo "!! keyed_noise properties do not hold here; refusing to spend GPU time."
    exit 1
}
python3 -I scripts/check_pair_coupling.py 7ciq 7dyn || true
python3 -I scripts/check_pair_coupling.py 7rzd 7rzj || true
python3 -I scripts/check_pair_coupling.py 4nny 4nnx || true

rc_all=0
for arm in keyed_off_fast keyed_on_fast_r1 keyed_on_fast_r2; do
    case "$arm" in
        keyed_off_fast) export BOLTZ_KEYED_NOISE=0 ;;
        *)              export BOLTZ_KEYED_NOISE=1 ;;
    esac
    echo
    echo "######## arm=$arm  BOLTZ_KEYED_NOISE=$BOLTZ_KEYED_NOISE  $(date +%H:%M:%S)"
    EVAL_CONFIG=../configs/mhc1_eval_phosbench_fast.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all \
    BOLTZ_SEED=20261208 \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc_all=1; }
done

echo
echo "######## arms finished, rc=$rc_all  $(date)"
# "COMPLETED" does not mean it did the work.
for arm in keyed_off_fast keyed_on_fast_r1 keyed_on_fast_r2; do
    n=$(ls "runs/eval_val99/$arm/structures" 2>/dev/null | wc -l)
    echo "  $arm: $n record dirs (expect 6)"
    [ "$n" -eq 6 ] || rc_all=1
done
# The gate must be seen to have turned on, per record, in the log.
echo "  keyed banner lines in this job's log: $(grep -c '\[keyed\]' logs/keyedfast.${SLURM_JOB_ID:-0}.out 2>/dev/null || echo 0)"

echo
echo "######## inertness on these six records"
python3 -I - <<'PY'
import hashlib, os
import numpy as np
root = "runs/eval_val99"
def dig(a, r):
    p = f"{root}/{a}/structures/{r}/coords.npz"
    if not os.path.exists(p):
        return None
    d = np.load(p)
    return hashlib.md5(np.ascontiguousarray(d["pred"], dtype=np.float32).tobytes()).hexdigest()[:12]
ids = [l.strip() for l in open("data/processed/phosbench_fast.txt") if l.strip()]
print(f"{'record':<8} {'pb_off':>14} {'keyed_off':>14} {'on_r1':>14} {'on_r2':>14}")
for r in ids:
    cells = [dig(a, r) for a in ("pb_off", "keyed_off_fast", "keyed_on_fast_r1", "keyed_on_fast_r2")]
    print(f"{r:<8} " + " ".join(f"{c or '--':>14}" for c in cells))
print()
print("inert  : pb_off == keyed_off  (gate off changes nothing)")
print("determ : on_r1 == on_r2       (keyed sampling reproducible)")
print("live   : on_r1 != keyed_off   (the gate actually turned on)")
PY

echo
echo "######## state contrast, keyed"
python3 -I scripts/score_state_contrast.py runs/eval_val99/keyed_on_fast_r1 2>&1 | tail -40
exit $rc_all
