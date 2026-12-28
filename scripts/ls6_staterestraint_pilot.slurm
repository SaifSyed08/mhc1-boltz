#!/bin/bash
# ======================================================================
# THE FULL PILOT for the P4-P5/P4-P7 state-defining distance restraint
# (PLAN_state_defining_distance_restraint.md), n=20/arm. Built on top of
# a smoke test (scripts/ls6_staterestraint_smoke.slurm, jobs 3718881 ->
# 3718947 -> 3719439) that found and fixed two real bugs (a nudge nested
# inside bond_projection's own gate; bond_projection never turned on) and
# finally closed clean: 12/12 chemically valid, restraint's directional
# effect on its two targeted distances confirmed three times over.
#
# WHY THIS RUNS NOW, WITH TWO QUESTIONS STILL OPEN, NOT ONE. The smoke
# test's own n=3/arm left two things genuinely unresolved, not failed:
#   (1) Criterion 3 (native chemistry beats forced chemistry at the same
#       target): held for the SEP-native comparison (C beats B), reversed
#       for the SER-native comparison (D beats A). Mixed at n=3.
#   (2) The actual endpoint, criterion 1 (conformational classification
#       shift): scripts/score_restraint_pilot.py -- built this session,
#       since no script named pool_classify.py (the plan's own reference)
#       ever existed anywhere in this repo -- found arm C comes back 0/3
#       7CIR-like on job 3719439's own samples, no different from the
#       other three arms. The two targeted distances move; the groove-
#       frame classification the plan actually cares about did not
#       visibly move, at n=3.
# Neither (1) nor (2) can be resolved by more weight-tuning on n=3 data,
# and both are exactly what the pre-registered n=20/arm design exists to
# settle (LEDGER_every_direction.md, 2026-12-28 entries). w=0.25 carries
# forward UNCHANGED and still untuned -- this is the pilot as designed,
# not a revised one.
#
# COST. Smoke test: 4 arms x 3 samples = 12 total, ~8 min of real compute
# (job 3719439: 01:18:51 -> 01:26:57). This pilot: 4 arms x 20 samples =
# 80 total, ~6.7x the samples at the same per-arm fixed cost (model load,
# gate checks) -- budgeted generously below, not linearly extrapolated.
#
# ARMS AND INPUTS: identical to the smoke test (chem_intervention_build.py's
# existing "none"/"sep4" arms; A/B/C/D 2x2 restated there in full).
# ======================================================================
#SBATCH -J mhc1-srpilot
#SBATCH -o logs/srpilot.%j.out
#SBATCH -e logs/srpilot.%j.err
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
source "$REPO/scripts/ls6_env.sh"
source "$REPO/.venv-ls6/bin/activate"
ls6_env_report

echo "state-restraint FULL PILOT $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

# ---- pre-flight gates (identical to the smoke test) ----------------------
python3 -I tests/test_state_restraint.py | tail -1 | grep -q "every mutant was caught" \
    || { echo "!! state_restraint tests fail"; exit 1; }
python3 -I tests/test_clash_guidance.py | tail -1 | grep -q "every mutant was caught" \
    || { echo "!! clash_guidance tests fail (state_restraint_patch refuses to coexist with it,"; \
         echo "!! but a broken sibling module in the same checkout is still worth catching)"; exit 1; }
grep -q "_bond_module" boltz-src/src/boltz/model/modules/diffusion.py \
    || { echo "!! bond projection patch not applied"; exit 1; }
grep -q "_staterestraint_module" boltz-src/src/boltz/model/modules/diffusion.py \
    || { echo "!! state restraint patch not applied -- run: python3 patches/state_restraint_patch.py boltz-src"; exit 1; }
if ! python3 -c "from boltz.main import cli" 2>/dev/null; then
    echo "!! the boltz predict CLI cannot import:"
    python3 -c "from boltz.main import cli" 2>&1 | tail -3
    exit 1
fi
for f in data/7ciq.cif data/7cir.cif; do
    [ -f "$f" ] || { echo "!! missing crystal truth $f -- score_restraint_pilot.py needs it"; exit 1; }
done
echo "== pre-flight gates: OK"

SEED="${SRPILOT_SEED:-20261227}"
SAMPLES="${SRPILOT_SAMPLES:-20}"
IN="${SRPILOT_IN:-data/chem_intervention}"
OUT="${SRPILOT_OUT:-runs/staterestraint_pilot}"
CKPT="$REPO/data/assets/boltz1_conf.ckpt"
W="${SRPILOT_W:-0.25}"
PEP_ASYM="${SRPILOT_PEP_ASYM:-2}"

python3 scripts/chem_intervention_build.py --out "$IN" || exit 1
for need in none sep4; do
    [ -f "$IN/$need.yaml" ] || { echo "!! missing $IN/$need.yaml"; exit 1; }
done

# target:P4P5_target:P4P7_target -- same crystal-measured values as the smoke test
SER_NATIVE="5.308:9.334"
SEP_NATIVE="3.321:7.729"
ARMS="A:none:$SER_NATIVE B:none:$SEP_NATIVE C:sep4:$SEP_NATIVE D:sep4:$SER_NATIVE"

rc=0
for spec in $ARMS; do
    IFS=: read -r name input p45 p47 <<< "$spec"
    yaml="$IN/$input.yaml"
    dest="$OUT/$name"
    mkdir -p "$dest"
    echo
    echo "######## arm=$name  input=$input  P4P5_target=$p45  P4P7_target=$p47  w=$W  n=$SAMPLES  $(date +%H:%M:%S)"
    BOLTZ_KEYED_NOISE=1 \
    BOLTZ_BOND_PROJECT=cn BOLTZ_BOND_SIGMA_MAX=30 \
    BOLTZ_RESTRAINT_P4P5_TARGET="$p45" BOLTZ_RESTRAINT_P4P5_W="$W" \
    BOLTZ_RESTRAINT_P4P7_TARGET="$p47" BOLTZ_RESTRAINT_P4P7_W="$W" \
    BOLTZ_RESTRAINT_PEP_ASYM="$PEP_ASYM" \
        boltz predict "$yaml" \
            --out_dir "$dest" \
            --checkpoint "$CKPT" \
            --cache "$REPO/data/assets/boltz_cache" \
            --devices 1 \
            --accelerator gpu \
            --recycling_steps 3 \
            --sampling_steps 200 \
            --diffusion_samples "$SAMPLES" \
            --output_format pdb \
            --no_potentials \
            --seed "$SEED" \
            --num_workers 2 \
            --override \
            --sampler_preset predict \
        2>&1 | tee "$dest/run.log" | tail -40
    n=$(compgen -G "$dest/boltz_results_*/predictions/*/*.pdb" 2>/dev/null | wc -l | tr -d " ")
    [ "${n:-0}" -eq "$SAMPLES" ] || { echo "!! arm=$name: $n/$SAMPLES pdb files, expected $SAMPLES"; rc=1; }
    nb=$(grep -c "^\[staterestraint\] P4-P" "$dest/run.log" 2>/dev/null || true)
    [ "${nb:-0}" -ge 2 ] || { echo "!! arm=$name: only $nb [staterestraint] setup banners, expected 2 (P4-P5 and P4-P7)"; rc=1; }
    echo "---- what the restraint matched in arm=$name (setup banners):"
    grep "^\[staterestraint\] P4-P" "$dest/run.log" | head -2
    echo "---- what the restraint did (final per-step report):"
    grep "^\[staterestraint\] .*nudged" "$dest/run.log" | tail -2
done

echo
echo "######## GATE 1: chemical validity across all 80 samples"
python3 scripts/check_chem_validity.py --root "$OUT"
cv_rc=$?
[ "$cv_rc" -eq 0 ] || { echo "!! chemical validity gate failed (rc=$cv_rc)"; rc=1; }

echo
echo "######## GATE 2: achieved P4-P5 / P4-P7 distances per arm (criterion 3 data)"
echo "######## (full-atom distances; structio.py's read_ca is CA-only and cannot see OG/O3P/NE)"
python3 - "$OUT" "$SER_NATIVE" "$SEP_NATIVE" <<'PYEOF'
import sys, glob, os

out_root, ser_native, sep_native = sys.argv[1], sys.argv[2], sys.argv[3]


def read_atoms(pdb_path):
    out = {}
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            chain = line[21]
            if chain != "C":
                continue
            name = line[12:16].strip()
            resi = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            out.setdefault(resi, {})[name] = xyz
    return out


def dist(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


for arm in ("A", "B", "C", "D"):
    pdbs = sorted(glob.glob(f"{out_root}/{arm}/boltz_results_*/predictions/*/*.pdb"))
    if not pdbs:
        print(f"{arm}: no PDBs found")
        continue
    p45s, p47s = [], []
    for p in pdbs:
        atoms = read_atoms(p)
        if 4 not in atoms or 5 not in atoms or 7 not in atoms:
            print(f"{arm}: {os.path.basename(p)} missing residue 4/5/7 on chain C")
            continue
        p4, p5, p7 = atoms[4], atoms[5], atoms[7]
        p4_atom = p4.get("O3P") or p4.get("OP3") or p4.get("OG")
        p5_atom = p5.get("NE")
        if p4_atom is None or p5_atom is None or "CA" not in p4 or "CA" not in p7:
            print(f"{arm}: {os.path.basename(p)} missing expected atom "
                  f"(P4 has {sorted(p4)}, P5 has {sorted(p5)})")
            continue
        p45s.append(dist(p4_atom, p5_atom))
        p47s.append(dist(p4["CA"], p7["CA"]))
    if p45s:
        mean45 = sum(p45s) / len(p45s)
        mean47 = sum(p47s) / len(p47s)
        sd45 = (sum((x - mean45) ** 2 for x in p45s) / len(p45s)) ** 0.5
        sd47 = (sum((x - mean47) ** 2 for x in p47s) / len(p47s)) ** 0.5
        print(f"{arm}: n={len(p45s)}  P4-P5 mean={mean45:.3f} sd={sd45:.3f} A   "
              f"P4-P7 mean={mean47:.3f} sd={sd47:.3f} A")

print(f"\nreference targets -- SER-native: {ser_native}   SEP-native: {sep_native}")
print("arms A and C restrain toward a target matching their own input chemistry;")
print("arms B and D restrain toward the OTHER chemistry's target (the mismatched test).")
PYEOF

echo
echo "######## GATE 3: groove-frame conformational classification (criterion 1, the real endpoint)"
python3 scripts/score_restraint_pilot.py --root "$OUT" --arms A B C D \
    --crystal-a data/7ciq.cif --crystal-b data/7cir.cif

echo
echo "######## done rc=$rc  $(date)"
exit "$rc"
