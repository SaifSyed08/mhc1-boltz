#!/bin/bash
set -u
cd /work/11751/saifsyed/ls6/mhc1-boltz
ARM=runs/eval_val99/capeval_zeroshot_4nny-4nnx_s20261214
LOG=drive_batch2.log
MAXFLIGHT=3

submit() {
  local name="$1" extra="$2" out="$3"
  sbatch --export=ALL --job-name="$name" \
    --wrap="cd /work/11751/saifsyed/ls6/mhc1-boltz && source .venv-ls6/bin/activate && export OMP_NUM_THREADS=4 && python3 -I scripts/analysis/openmm_interface_score.py --arm $ARM $extra --n-resample 36 --seed 7 --out $ARM/$out" \
    -p development -N 1 -n 1 -t 01:30:00 -A MCB26003 \
    -o logs/${name}.%j.out -e logs/${name}.%j.err
}

declare -a NAMES=(
  "iscore_7cir_s12_ser"
  "iscore_7cir_s0_sep_m"
  "iscore_7cir_s0_ser_m"
  "iscore_7ciq_s0_ser_m"
  "iscore_7ciq_s0_sep_m"
)
declare -a EXTRAS=(
  "--id 7cir --sample 12 --dephospho 379"
  "--id 7cir --sample 0"
  "--id 7cir --sample 0 --dephospho 379"
  "--id 7ciq --sample 0"
  "--id 7ciq --sample 0 --phosphorylate 379"
)
declare -a OUTS=(
  "interface_score_7cir_s12_ser_n36_matched.json"
  "interface_score_7cir_s0_sep_n36_matched.json"
  "interface_score_7cir_s0_ser_n36_matched.json"
  "interface_score_7ciq_s0_ser_n36_matched.json"
  "interface_score_7ciq_s0_sep_n36_matched.json"
)

i=0
n=${#NAMES[@]}
echo "$(date -Is) driver started, $n jobs queued behind the existing 3" >> $LOG
while [ $i -lt $n ]; do
  running=$(squeue -u saifsyed -h -o %j | grep -c ^iscore_)
  if [ "$running" -lt "$MAXFLIGHT" ]; then
    jid=$(submit "${NAMES[$i]}" "${EXTRAS[$i]}" "${OUTS[$i]}" 2>&1 | tee -a $LOG | grep -oP d+)
    echo "$(date -Is) submitted ${NAMES[$i]} as job $jid ($((i+1))/$n)" >> $LOG
    i=$((i+1))
  else
    sleep 60
  fi
done
echo "$(date -Is) all $n jobs submitted; driver exiting" >> $LOG
