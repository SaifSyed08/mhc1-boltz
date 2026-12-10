#!/bin/bash
# Submit a job to LS6 and print a single line that says what to watch.
#
# WHY THIS EXISTS. Jobs were repeatedly submitted and then left unchecked until
# someone asked. Worse, two of them (3661087, 3661353) had already FAILED while
# being reported as pending, because `squeue` shows nothing for a finished job
# and the failure only lives in `sacct` and the .err file. A job that vanishes
# from the queue looks identical to a job that never existed.
#
# So: never read job state from `squeue` alone. This prints the sacct command
# that gives the truth, and a one-shot watcher that blocks until the job
# actually leaves the queue and then reports its real outcome.
#
# Usage:
#   scripts/submit_and_watch.sh scripts/ls6_mol1.slurm
#   VAR=val scripts/submit_and_watch.sh scripts/ls6_chem_intervention.slurm
set -uo pipefail

SCRIPT="${1:?usage: submit_and_watch.sh <slurm script> [sbatch args...]}"
shift || true

out=$(ssh ls6 "cd \$WORK/mhc1-boltz && sbatch $* '$SCRIPT'" 2>&1)
echo "$out"
jid=$(echo "$out" | grep -oE '[0-9]{6,}' | head -1)
if [ -z "$jid" ]; then
    echo "!! no job id parsed -- not submitted, nothing to watch"
    exit 1
fi

cat <<EOF

job $jid submitted. Truth comes from sacct, not squeue:

  ssh ls6 'sacct -j $jid --format=JobName%14,State,Elapsed,ExitCode -X'

Blocking watcher (run with run_in_background):

  scripts/watch_job.sh $jid

EOF
