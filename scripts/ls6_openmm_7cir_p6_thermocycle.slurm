#!/bin/bash
# ======================================================================
# 7CIR thermodynamic-cycle leg of Ernest's proposed check: does adding a
# hypothetical P6 phosphate to 7CIR's REAL, UNDISPLACED backbone cost
# substantially more energy than 7DYN's real P6 phosphate costs on its
# own REAL, DISPLACED backbone (already known: +87 kJ/mol, native vs
# dephospho381, see ls6_openmm_7dyn_p6_byresidue.slurm)? Uses the
# existing --phosphorylate flag (geometric transplant of 7CIR's own
# real SEP379/P4 phosphate onto residue 381/P6's frame), same n=24,
# seed=0 convention as the 7DYN legs so totals are directly comparable.
# Two legs on 7CIR's OWN backbone: real (P6 unmodified, SER) vs
# hypothetical (P6 phosphorylated via transplant) -- the difference is
# the real energy penalty of adding P6 to an UNDISPLACED backbone.
# ======================================================================
#SBATCH -J mhc1-openmm-7cir-thermo
#SBATCH -o logs/openmm_7cir_thermo.%j.out
#SBATCH -e logs/openmm_7cir_thermo.%j.err
#SBATCH -p development
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 02:00:00
#SBATCH -A MCB26003

set -uo pipefail
REPO="$WORK/mhc1-boltz"
cd "$REPO"
source .venv-ls6/bin/activate

echo "7CIR P6 thermodynamic-cycle leg $(date)  job ${SLURM_JOB_ID:-none}  host $(hostname)"

POOL="runs/eval_val99/conf_real_20261216"

python3 -I -c "import openmm" 2>/dev/null \
    || { echo "!! OpenMM does not import in this venv"; exit 1; }
echo "== pre-flight: OpenMM imports OK"

echo
echo "######## GATE: openmm_interface_score.py --selfcheck"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7cir --selfcheck
sc_rc=$?
[ "$sc_rc" -eq 0 ] || { echo "!! selfcheck failed (rc=$sc_rc) -- refusing to trust any comparison below"; exit 1; }

echo
echo "######## 7cir true, REAL (P6 unmodified, SER381, backbone undisplaced)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7cir \
    --sample true --n-resample 24 --seed 0 --by-residue \
    --out "$POOL/ifscore_7cir_true_realP6unmod_byres.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! real-P6-unmod leg failed (rc=$rc) -- stopping"; exit 1; }

echo
echo "######## 7cir true, --phosphorylate 381 (hypothetical SEP6 grafted on, backbone undisplaced)"
python3 -I scripts/analysis/openmm_interface_score.py \
    --arm "$POOL" --id 7cir \
    --sample true --phosphorylate 381 --n-resample 24 --seed 0 --by-residue \
    --out "$POOL/ifscore_7cir_true_hypotheticalP6_byres.json"
rc=$?; [ "$rc" -eq 0 ] || { echo "!! hypothetical-P6 leg failed (rc=$rc) -- stopping"; exit 1; }

echo
echo "######## done $(date)"
