#!/bin/bash
# ======================================================================
# Per-residue interface-energy decomposition (Ernest's step 6), native
# 7DYN (both SEP4+SEP6) vs --dephospho 381 (P6 stripped, P4 stays) on the
# SAME real, shifted backbone -- which receptor residues' interactions
# actually change when P6's phosphate is removed. Uses the new
# --by-residue flag added to openmm_interface_score.py tonight
# (2026-12-31): interface_energy() additively returns a by_residue dict,
# verified against mean_total by direct sum before this job was written
# (smoke test: sum of per-residue totals matched mean_total to 1e-11).
# Reuses the exact native/dephospho381 legs already proven this session
# (ls6_openmm_7dyn_sites.slurm), same seed=0, same n-resample=24, so the
# per-draw accounting lines up with the already-reported totals
# (-3743.34 native, -3754.29 dephospho381, kJ/mol).
# ======================================================================
#SBATCH -J mhc1-openmm-byres
#SBATCH -o logs/openmm_byres.%j.out
#SBATCH -e logs/openmm_byres.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

echo "7DYN P6 per-residue decomposition $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

POOL="runs/eval_val99/conf_real_20261216"

python3 -I -c "import openmm" 2>/dev/null \
    || { echo "!! OpenMM does not import in this venv"; exit 1; }
grep -q "by_residue" scripts/analysis/openmm_interface_score.py \
    || { echo "!! openmm_interface_score.py does not carry the by_residue patch -- refusing"; exit 1; }
echo "== pre-flight: OpenMM imports OK, by_residue patch present"

echo
echo "######## GATE: openmm_interface_score.py --selfcheck"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7cir --selfcheck
sc_rc=$?
[ "$sc_rc" -eq 0 ] || { echo "!! selfcheck failed (rc=$sc_rc) -- refusing to trust any comparison below"; exit 1; }

echo
echo "######## 7dyn true, native (both sites phosphorylated, SEP4+SEP6), by-residue"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7dyn \
    --sample true --n-resample 24 --seed 0 --by-residue \
    --out "$POOL/ifscore_7dyn_true_native_byres.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! native leg failed (rc=$rc) -- stopping"; exit 1; }

echo
echo "######## 7dyn true, --dephospho 381 (P6 stripped, P4 stays), by-residue"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7dyn \
    --sample true --dephospho 381 --n-resample 24 --seed 0 --by-residue \
    --out "$POOL/ifscore_7dyn_true_dephospho381_byres.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! dephospho381 leg failed (rc=$rc) -- stopping"; exit 1; }

echo
echo "######## done $(date)"
