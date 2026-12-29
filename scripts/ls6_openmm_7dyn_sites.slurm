#!/bin/bash
# ======================================================================
# Companion to ls6_openmm_7ciq_sites.slurm: same site-specific electro-
# static question, opposite direction. 7DYN's own backbone has BOTH
# sites natively phosphorylated (SEP4 + SEP6). This job asks what each
# site contributes WHEN THE OTHER IS ALREADY PHOSPHORYLATED -- i.e.
# whether the ~570 kcal/mol P4 effect already found on 7CIR (P4 alone)
# holds, grows, or shrinks in the presence of P6, and what P6's own
# contribution looks like in context.
#
# Resnums confirmed directly from data/processed/structures/7dyn.npz:
# row 379 (res_idx=3) and row 381 (res_idx=5) are both SEP. Matches
# 7cir/7ciq's own numbering exactly (same peptide, same chain).
#
# Uses --dephospho, already proven this session on 7cir (job 3719522) --
# unlike the 7ciq companion job, nothing here exercises an untested code
# path.
#
# n-resample=24: same reasoning as the 7ciq companion job -- fits 3 legs
# (native baseline + 2 single-site dephospho legs) inside qdevelopment's
# confirmed 2-hour hard cap (sacctmgr: MaxWall=02:00:00).
# ======================================================================
#SBATCH -J mhc1-openmm-7dyn-sites
#SBATCH -o logs/openmm_7dyn_sites.%j.out
#SBATCH -e logs/openmm_7dyn_sites.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

echo "7DYN site-specific dephospho legs $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

POOL="runs/eval_val99/conf_real_20261216"

for f in scripts/analysis/openmm_energy_scan.py scripts/analysis/openmm_minimize.py; do
    grep -q "BUGFIX (2026-12-24)" "$f" \
        || { echo "!! $f does not carry the position/topology fix -- refusing to run"; exit 1; }
done
grep -q "BUGFIX (2026-12-28)" scripts/analysis/openmm_energy_scan.py \
    || { echo "!! openmm_energy_scan.py does not carry the unresolved-residue fix -- refusing to run (this is the exact fix this job depends on)"; exit 1; }
python3 -I -c "import openmm" 2>/dev/null \
    || { echo "!! OpenMM does not import in this venv"; exit 1; }
echo "== pre-flight: fix markers present, OpenMM imports OK"

echo
echo "######## confirming 7dyn's own residue identity at rows 379/381"
python3 -I - <<'PYEOF'
import numpy as np
d = np.load("data/processed/structures/7dyn.npz", allow_pickle=True)
res = d["residues"]
names = [n.decode() if isinstance(n, bytes) else str(n) for n in res["name"]]
for i in (379, 381):
    print(f"7dyn row {i}: {names[i]} (res_idx={res['res_idx'][i]})")
    assert names[i] == "SEP", f"expected SEP at row {i}, found {names[i]} -- refusing to proceed"
print("confirmed: both rows are SEP -- safe to --dephospho each independently")
PYEOF
[ $? -eq 0 ] || { echo "!! residue identity check failed"; exit 1; }

echo
echo "######## GATE: openmm_interface_score.py --selfcheck"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7cir --selfcheck
sc_rc=$?
[ "$sc_rc" -eq 0 ] || { echo "!! selfcheck failed (rc=$sc_rc) -- refusing to trust any comparison below"; exit 1; }

echo
echo "######## 7dyn true, native (both sites phosphorylated, SEP4+SEP6)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7dyn \
    --sample true --n-resample 24 --seed 0 \
    --out "$POOL/ifscore_7dyn_true_native.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! native leg failed (rc=$rc) -- stopping, not reporting a partial 'done'"; exit 1; }

echo
echo "######## 7dyn true, --dephospho 379 (remove P4 only, P6 stays SEP)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7dyn \
    --sample true --dephospho 379 --n-resample 24 --seed 0 \
    --out "$POOL/ifscore_7dyn_true_dephospho379.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! dephospho379 leg failed (rc=$rc) -- stopping, not reporting a partial 'done'"; exit 1; }

echo
echo "######## 7dyn true, --dephospho 381 (remove P6 only, P4 stays SEP)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7dyn \
    --sample true --dephospho 381 --n-resample 24 --seed 0 \
    --out "$POOL/ifscore_7dyn_true_dephospho381.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! dephospho381 leg failed (rc=$rc) -- stopping, not reporting a partial 'done'"; exit 1; }

echo
echo "######## done $(date)"
