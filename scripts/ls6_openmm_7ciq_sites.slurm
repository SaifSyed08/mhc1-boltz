#!/bin/bash
# ======================================================================
# Deepen the OpenMM interface-score work past RESULT_openmm_rerun_fixed_
# coordinates.md's single backbone/single leg (7CIR native vs dephospho
# P4 only). This job runs the REVERSE direction on 7CIQ's own fully
# UNMODIFIED backbone (SER4, SER6, no SEP anywhere): native vs each site
# phosphorylated independently via --phosphorylate's local-frame
# transplant. Tests (a) whether 7CIR's already-found P4 electrostatic
# effect (~570 kcal/mol, p=2.6e-06) replicates on a DIFFERENT backbone,
# and (b) P6's own electrostatic contribution, never tested before --
# directly complementing RESULT_p6_clash_mechanism.md's geometric
# (clash) account of P6 with an energetic one.
#
# FIRST REAL USE OF --phosphorylate. Its local-frame geometry
# (DONOR_LOCAL_PHOS_NM) was only self-consistency-checked by re-applying
# it to 7CIR's OWN frame (round-trips to <1e-4 A) -- that is a geometry
# check, not an end-to-end run on a different target. This job is the
# first time it is actually exercised through OpenMM on 7ciq. Read the
# output with that in mind; the gates below fail loudly rather than
# silently if something is wrong.
#
# Resnums confirmed directly (not trusted from any docstring), via
# data/processed/structures/7ciq.npz: res_idx=3 (row 379) = SER, the
# peptide's own P4; res_idx=5 (row 381) = SER, P6. Confirmed 0 SEP/TPO/
# PTR residues anywhere in 7ciq.
#
# n-resample=24, not 36: fitting 3 legs (baseline + 2 phosphorylate
# comparisons) inside the development QOS's hard 2-hour cap (confirmed
# via sacctmgr, not assumed -- qdevelopment MaxWall=02:00:00). The
# already-validated 7CIR result reached p=2.6e-06 at n=36 with a large
# effect size (t=-5.6) -- n=24 trades some power for fitting the time
# budget, not a cherry-pick; flagged plainly in the write-up.
#
# DIRECTORY DISCIPLINE: CWD stays $REPO throughout, matching
# ls6_openmm_rerun_fixed.slurm's own established convention -- never cd
# into scripts/analysis (breaks sys.path.insert and the hardcoded
# data/processed/structures/{id}.npz path).
# ======================================================================
#SBATCH -J mhc1-openmm-7ciq-sites
#SBATCH -o logs/openmm_7ciq_sites.%j.out
#SBATCH -e logs/openmm_7ciq_sites.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

echo "7CIQ site-specific phosphorylate legs $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

POOL="runs/eval_val99/conf_real_20261216"
SRC_7CIQ_ARM="runs/eval_val99/keyed_off"

# ---- pre-flight: the position/topology fix must be live -----------------
for f in scripts/analysis/openmm_energy_scan.py scripts/analysis/openmm_minimize.py; do
    grep -q "BUGFIX (2026-12-24)" "$f" \
        || { echo "!! $f does not carry the position/topology fix -- refusing to run"; exit 1; }
done
python3 -I -c "import openmm" 2>/dev/null \
    || { echo "!! OpenMM does not import in this venv"; exit 1; }
echo "== pre-flight: fix markers present, OpenMM imports OK"

# ---- add 7ciq's validated crystal-truth coords into the shared pool, ----
# if not already there (additive only -- never touches 7cir/7dyn's own) --
if [ ! -f "$POOL/structures/7ciq/coords.npz" ]; then
    mkdir -p "$POOL/structures/7ciq"
    cp "$SRC_7CIQ_ARM/structures/7ciq/coords.npz" "$POOL/structures/7ciq/coords.npz"
    echo "== copied 7ciq/coords.npz from $SRC_7CIQ_ARM into $POOL (order_ok verified interactively before this job was submitted)"
else
    echo "== $POOL/structures/7ciq/coords.npz already present"
fi

# ---- confirm 379/381 are really SER on 7ciq, not trusted blind ----------
echo
echo "######## confirming 7ciq's own residue identity at rows 379/381"
python3 -I - <<'PYEOF'
import numpy as np
d = np.load("data/processed/structures/7ciq.npz", allow_pickle=True)
res = d["residues"]
names = [n.decode() if isinstance(n, bytes) else str(n) for n in res["name"]]
for i in (379, 381):
    print(f"7ciq row {i}: {names[i]} (res_idx={res['res_idx'][i]})")
    assert names[i] == "SER", f"expected SER at row {i}, found {names[i]} -- refusing to proceed"
print("confirmed: both rows are SER -- safe to --phosphorylate")
PYEOF
[ $? -eq 0 ] || { echo "!! residue identity check failed"; exit 1; }

echo
echo "######## GATE: openmm_interface_score.py --selfcheck"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7cir --selfcheck
sc_rc=$?
[ "$sc_rc" -eq 0 ] || { echo "!! selfcheck failed (rc=$sc_rc) -- refusing to trust any comparison below"; exit 1; }

echo
echo "######## 7ciq true, native (fully unmodified, SER4+SER6)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7ciq \
    --sample true --n-resample 24 --seed 0 \
    --out "$POOL/ifscore_7ciq_true_native.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! native leg failed (rc=$rc) -- stopping, not reporting a partial 'done'"; exit 1; }

echo
echo "######## 7ciq true, --phosphorylate 379 (graft P4's phosphate onto SER4)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7ciq \
    --sample true --phosphorylate 379 --n-resample 24 --seed 0 \
    --out "$POOL/ifscore_7ciq_true_phospho379.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! phospho379 leg failed (rc=$rc) -- stopping, not reporting a partial 'done'"; exit 1; }

echo
echo "######## 7ciq true, --phosphorylate 381 (graft P6's phosphate onto SER6)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7ciq \
    --sample true --phosphorylate 381 --n-resample 24 --seed 0 \
    --out "$POOL/ifscore_7ciq_true_phospho381.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! phospho381 leg failed (rc=$rc) -- stopping, not reporting a partial 'done'"; exit 1; }

echo
echo "######## done $(date)"
