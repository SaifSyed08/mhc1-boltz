#!/bin/bash
# Block until an LS6 job leaves the queue, then report what it ACTUALLY did.
#
# Reports from sacct rather than squeue, because a job missing from squeue has
# either finished or failed and squeue cannot tell you which -- that confusion
# had two failed jobs (3661087, 3661353) reported as pending for an hour.
#
# Also greps the .err file for the specific failure modes this project keeps
# hitting, so the answer is "it died on X" rather than "it failed".
#
# Usage:  scripts/watch_job.sh 3661323 [poll_seconds] [max_polls]
set -uo pipefail

JID="${1:?usage: watch_job.sh <jobid> [poll_seconds] [max_polls]}"
POLL="${2:-60}"
MAX="${3:-150}"

for _ in $(seq 1 "$MAX"); do
    st=$(ssh ls6 "squeue -h -j $JID -o '%T'" 2>/dev/null)
    [ -z "$st" ] && break
    sleep "$POLL"
done

ssh ls6 "cd \$WORK/mhc1-boltz && \
echo '=== sacct (the authoritative state) ==='; \
sacct -j $JID --format=JobName%14,State,Elapsed,ExitCode -X 2>/dev/null | tail -3; \
echo '=== known failure modes in this project ==='; \
for pat in 'KeyError' 'NameError' 'ReferenceDataMissing' 'LayerNorm' 'CUDA out of memory' \
           'over 98% allocated' 'Unable to load or build' 'No such file'; do \
  n=\$(grep -ci \"\$pat\" logs/*${JID}.err 2>/dev/null | awk -F: '{s+=\$2} END {print s+0}'); \
  [ \"\${n:-0}\" -gt 0 ] && echo \"  \$pat: \$n\"; \
done; \
echo '  (nothing listed = none of the usual suspects)'; \
echo '=== structures produced ==='; \
find runs -newermt '-6 hours' \\( -name '*.cif' -o -name '*.pdb' \\) 2>/dev/null | \
  sed 's|/[^/]*\$||' | sort | uniq -c | sort -rn | head -8; \
echo '=== last lines of stdout ==='; \
tail -5 logs/*${JID}.out 2>/dev/null"
