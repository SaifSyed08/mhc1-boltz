#!/bin/bash
# ======================================================================
# THE FIX, TESTED ON TWO INDEPENDENT AXES.
#
# WHAT IS BEING FIXED. Upstream's tokenizer gives a non-standard residue one
# token per atom and hard-codes every one of those tokens to `res_type = unk`;
# `res["res_type"]`, which the preprocessed data does carry, is never read
# (reports/RESULT_identity_xor_geometry.md). Everything else about the residue
# does reach the model: its atoms, names, elements, charges, chirality, and a
# chemically correct reference conformer (SEP's OG-P is 1.706 A in 7cir), all
# sharing ONE reference frame because ref_space_uid is keyed on the residue
# rather than the token. So `res_type` is the single missing feature, and
# patches/atom_parent_typing.py supplies it and changes nothing else -- no
# tokenisation change, no atom list change, no reference-conformer change.
#
# THREE ARMS.
#   off      upstream behaviour, res_type = unk. The baseline.
#   parent   res_type = the parent standard residue (SEP->SER, TPO->THR,
#            PTR->TYR, OSE->SER, E7P->SER).
#   sham     res_type = TRP for every modified residue. SPECIFICITY CONTROL:
#            identical atom list, identical tokenisation, identical number of
#            typed tokens -- only the identity is wrong. If `sham` moves the
#            metrics as much as `parent`, then what helped was "a token that is
#            not unk", not chemical identity, and the mechanistic claim fails
#            even if the numbers improve. Without this arm a win is
#            uninterpretable.
#
# TWO AXES, and the chemistry one is the more decisive because its null is a
# covalent bond length rather than a crystal comparison.
#
#   CHEMISTRY (pre-registered): peptide bonds touching a modified residue are
#   outside 1.20-1.45 A 30.0% of the time vs 5.1% for bonds in the same
#   records, 11/11 records worse, p=0.0010
#   (RESULT_the_defect_is_at_the_modified_bond.md). `parent` should pull the
#   touching rate toward the distant rate. `sham` should not. The paired
#   by-record test is the one that counts; the pooled bucket rates are not
#   independent observations.
#
#   CONFORMATION (pre-registered): the gated state contrast, which at 10
#   samples could not score the headline pair at all. Reported gated AND
#   ungated, always together, with the gated one quoted.
#
# WHAT WOULD MAKE ME CALL THIS A FAILURE, written before the data exists:
#   * `sham` matching `parent` on the chemistry axis.
#   * `parent` lowering the touching rate but RAISING the distant or control
#     rate -- that is damage traded for a headline, not a fix.
#   * `parent` improving chemistry while the controls (7rzd/7rzj, 7s8f/7s8a,
#     7s7e/7s7f) start moving conformationally. Specificity is the point.
#   * fewer than 21 record dirs or fewer than 50 samples in any arm.
#
# PREREQUISITE, enforced below rather than assumed: boltz-src must be in the
# declared keyed+typing state. Do NOT apply the patch while another job is
# running out of this tree.
#
# COST. 3 arms x 21 records x 50 samples, ~65 min/arm on 3 A100s, ~3.3 h.
# ======================================================================
#SBATCH -J mhc1-typing
#SBATCH -o logs/typing.%j.out
#SBATCH -e logs/typing.%j.err
#SBATCH -p gpu-a100
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 08:00:00
#SBATCH -A MCB26003
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=saif.s@utexas.edu

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"

echo "=============================================================="
echo " atom parent typing, 50 samples   $(date)"
echo " host: $(hostname)   job: ${SLURM_JOB_ID:-none}"
echo "=============================================================="

# The gate decides which samples count, so it proves it can reject before any
# GPU time is spent. A gate that cannot reject would pass everything in silence.
python3 -I scripts/check_chem_validity.py --self-test || {
    echo "!! the validity gate failed its own self-test; refusing to run."
    exit 1
}
python3 -I tests/test_keyed_noise.py >/dev/null || {
    echo "!! keyed_noise properties do not hold; refusing to run."
    exit 1
}

# Refuse unless the typing patch is actually applied. BOLTZ_ATOM_TYPING on an
# unpatched tree is silently inert, and three identical arms would look like a
# clean negative result.
if ! grep -q "BOLTZ_ATOM_TYPING" boltz-src/src/boltz/data/tokenize/boltz.py; then
    echo "!! patches/atom_parent_typing.py is NOT applied to boltz-src."
    echo "!! Every arm would be identical and the run would read as a negative."
    echo "!! Apply it, regenerate the expected diff, then resubmit."
    exit 1
fi

rc_all=0
for arm in typing_off typing_parent typing_sham; do
    case "$arm" in
        typing_off)    export BOLTZ_ATOM_TYPING=off ;;
        typing_parent) export BOLTZ_ATOM_TYPING=parent ;;
        typing_sham)   export BOLTZ_ATOM_TYPING=sham ;;
    esac
    export BOLTZ_KEYED_NOISE=1          # matched noise across states throughout
    echo
    echo "######## arm=$arm  BOLTZ_ATOM_TYPING=$BOLTZ_ATOM_TYPING  $(date +%H:%M:%S)"
    EVAL_CONFIG=../configs/mhc1_eval_phosbench21_s50.yaml \
    EVAL_CKPTS="$arm:data/assets/boltz1_conf.ckpt" \
    STRUCTURE_DUMP_IDS=all \
    BOLTZ_SEED=20261208 \
    BOLTZ_DROP_LEAVING_ATOMS="${BOLTZ_DROP_LEAVING_ATOMS:-0}" \
        bash scripts/ls6_eval_val99.slurm || { echo "!! $arm failed"; rc_all=1; }
done

echo
echo "######## arms finished, rc=$rc_all  $(date)"
for arm in typing_off typing_parent typing_sham; do
    d="runs/eval_val99/$arm/structures"
    n=$(ls "$d" 2>/dev/null | wc -l)
    echo "  $arm: $n record dirs"
    [ "$n" -eq 21 ] || { echo "  !! expected 21 records in $arm"; rc_all=1; }
    echo -n "    sample counts: "
    python3 -I -c "
import glob,numpy as np
print(sorted({len(np.load(f)['pred']) for f in glob.glob('$d/*/coords.npz')}))" 2>/dev/null
done

# THE ARMS MUST DIFFER. If typing_off and typing_parent produce bit-identical
# coordinates then the environment switch never reached the tokenizer, and
# "no effect" would be a statement about plumbing, not about the model.
echo
echo "######## arms-differ check (without this, a null result is meaningless)"
python3 -I -c "
import glob, os, numpy as np
a='runs/eval_val99/typing_off/structures'; b='runs/eval_val99/typing_parent/structures'
ids=sorted(os.listdir(a)) if os.path.isdir(a) else []
same=diff=0
for r in ids:
    fa, fb = f'{a}/{r}/coords.npz', f'{b}/{r}/coords.npz'
    if not (os.path.exists(fa) and os.path.exists(fb)): continue
    x, y = np.load(fa)['pred'], np.load(fb)['pred']
    if x.shape==y.shape and np.array_equal(x,y): same+=1
    else: diff+=1
print(f'  identical records: {same}   differing: {diff}')
if diff==0:
    print('  !! FAIL: typing_parent is bit-identical to typing_off. The switch')
    print('  !! never reached the tokenizer; no conclusion is available.')
    raise SystemExit(1)
print('  ok: the typing switch demonstrably changes the computation.')
" || rc_all=1

echo
echo "######## AXIS 1 -- CHEMISTRY (the decisive one)"
for arm in typing_off typing_parent typing_sham; do
    echo "---- $arm"
    python3 -I scripts/check_chem_validity.py --dumps "runs/eval_val99/$arm" \
        --max-show 3 2>/dev/null | tail -3
    python3 -I scripts/score_backbone_defect.py "runs/eval_val99/$arm" \
        2>/dev/null | sed -n '/^  class/,/^    exact sign test/p'
done

echo
echo "######## AXIS 2 -- CONFORMATION"
for arm in typing_off typing_parent typing_sham; do
    echo "---- $arm (chemically valid samples only, the quoted table)"
    python3 -I scripts/score_state_contrast.py "runs/eval_val99/$arm" \
        --chem-gate || rc_all=1
done
echo
echo "---- typing_parent, ALL samples (reported beside the gated one, never alone)"
python3 -I scripts/score_state_contrast.py runs/eval_val99/typing_parent || rc_all=1

echo
echo "######## done rc=$rc_all  $(date)"
exit "$rc_all"
