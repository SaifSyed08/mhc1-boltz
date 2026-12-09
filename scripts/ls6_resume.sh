#!/bin/bash
# Everything that was blocked on cluster access, in priority order.
# Run AFTER scripts/ls6_login.sh has opened the socket. Needs no typing.
#
# ORDER IS DELIBERATE: evaluation first, new jobs second. The eval is what turns
# compute already spent into numbers that can go in front of people; submitting
# more work first just lengthens the queue ahead of it.
set -uo pipefail

HOSTALIAS="${1:-ls6}"
say(){ printf '%s\n' "$*"; }

if ! ssh -O check "$HOSTALIAS" 2>/dev/null; then
    say "!! no master connection to $HOSTALIAS."
    say "!! run:  bash scripts/ls6_login.sh"
    exit 2
fi
say "=== socket OK ==="

say ""
say "=== 0. sync the repo on the cluster ==="
ssh "$HOSTALIAS" 'cd $WORK/mhc1-boltz && git fetch -q origin && git reset -q --hard origin/master && git log --oneline -1'

say ""
say "=== 1. what is running, what finished ==="
ssh "$HOSTALIAS" 'squeue -u $USER -o "%.10i %.14j %.8T %.10M %R" 2>/dev/null; \
  echo "-- best-of-N seed runs present:"; \
  ls -d $WORK/mhc1-boltz/runs/eval_val99/bon_* 2>/dev/null | wc -l; \
  echo "-- chem intervention arms present:"; \
  ls $WORK/mhc1-boltz/runs/chem_intervention/*/ -d 2>/dev/null | wc -l'

say ""
say "=== 2. EVAL FIRST: the post-cutoff stratification (was blocked) ==="
# 29 genuinely-unseen records against 70 inside every model's training window.
# Pure analysis of runs already on disk; no GPU, no queue.
ssh "$HOSTALIAS" 'cd $WORK/mhc1-boltz && python3 -I scripts/cutoff_strata.py 2>&1 | tail -40' \
  | tee /tmp/mhc1_cutoff_strata.out

say ""
say "=== 3. EVAL: best-of-N, if the seeds have landed ==="
ssh "$HOSTALIAS" 'cd $WORK/mhc1-boltz && \
  n=$(ls -d runs/eval_val99/bon_* 2>/dev/null | wc -l); \
  if [ "$n" -ge 2 ]; then python3 -I scripts/bestofn_curve.py 2>&1 | tail -40; \
  else echo "   only $n seed dirs; skipping until more land"; fi' \
  | tee /tmp/mhc1_bestofn.out

say ""
say "=== 4. EVAL: chemistry intervention, if it produced structures ==="
ssh "$HOSTALIAS" 'cd $WORK/mhc1-boltz && \
  if ls runs/chem_intervention/*/*/ >/dev/null 2>&1; then \
    python3 -I scripts/chem_intervention_analyze.py --frame groove180 2>&1 | tail -45; \
  else echo "   no arm outputs yet"; fi' \
  | tee /tmp/mhc1_chem.out

say ""
say "=== 5. NEW WORK: Protenix setup, on the LOGIN node (needs network) ==="
ssh "$HOSTALIAS" 'cd $WORK/mhc1-boltz && bash scripts/ls6_protenix_setup.sh 2>&1 | tail -30'

say ""
say "=== 6. NEW WORK: submit Protenix ==="
ssh "$HOSTALIAS" 'cd $WORK/mhc1-boltz && \
  if [ -d .venv-protenix ] && [ -s runs/protenix/inputs/zhao.json ]; then \
    sbatch scripts/ls6_protenix.slurm; \
  else echo "   setup incomplete; not submitting"; fi'

say ""
say "=== final queue ==="
ssh "$HOSTALIAS" 'squeue -u $USER -o "%.10i %.14j %.8T %.10M %R"'
say ""
say "outputs saved to /tmp/mhc1_cutoff_strata.out, /tmp/mhc1_bestofn.out, /tmp/mhc1_chem.out"
