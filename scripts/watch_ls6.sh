#!/bin/bash
# Portable to bash 3.2 (stock macOS): no associative arrays. See the note at
# `seen=""` -- getting this wrong cost a session of unread stderr.
# Poll LS6 and emit one line per state TRANSITION for the jobs named in
# JOBS (space-separated). Exits once every job is terminal.
#
# Coverage matters more than tidiness here: a watcher that greps only for
# COMPLETED is silent through a crashloop, and silence looks exactly like
# "still running". This emits on RUNNING and on EVERY terminal state, and for a
# failure it also ships the tail of the job's log so no second round trip is
# needed to know why. Six jobs died at a patch guard in 5 s today and nothing
# said so.
JOBS="${JOBS:?set JOBS}"
REPO=/work/11751/saifsyed/ls6/mhc1-boltz
TERMINAL='COMPLETED|FAILED|TIMEOUT|CANCELLED|NODE_FAIL|OUT_OF_MEMORY|PREEMPTED|BOOT_FAIL|DEADLINE'
# PORTABLE STATE TABLE. `declare -A` needs bash 4; macOS ships bash 3.2, where
# this script printed "declare: -A: invalid option" to stderr on EVERY arming of
# this session and kept going. It happened to still work, because job IDs are
# numeric and `seen[3673737]=X` degrades to a sparse integer-indexed array -- one
# non-numeric ID away from silently losing the state table. A monitor only
# surfaces stdout, so the error sat unread in the task output file for hours.
# A flat "id=state" string needs no associative arrays and works on bash 3.2.
seen=""
remaining=$(echo $JOBS | wc -w | tr -d ' ')

while [ "$remaining" -gt 0 ]; do
  # One ssh per tick. `|| true` so a dropped connection never kills the watch.
  tbl=$(ssh -o BatchMode=yes -o ConnectTimeout=20 ls6 \
        "sacct -j $(echo $JOBS | tr ' ' ',') -X -n -o JobID,JobName%22,State%14,Elapsed" 2>/dev/null || true)
  [ -z "$tbl" ] && { sleep 45; continue; }

  while read -r id name state elapsed; do
    [ -z "$id" ] && continue
    prev=$(printf '%s\n' "$seen" | sed -n "s/^$id=//p" | tail -1)
    [ "$state" = "$prev" ] && continue
    seen="$seen
$id=$state"
    # PENDING is noise; everything else is a line worth reading.
    case "$state" in
      PENDING) continue ;;
      RUNNING) echo "[ls6] $name ($id) RUNNING ${elapsed}" ;;
      COMPLETED) echo "[ls6] $name ($id) COMPLETED in ${elapsed}" ;;
      *)
        echo "[ls6] $name ($id) $state after ${elapsed} -- tail follows"
        ssh -o BatchMode=yes -o ConnectTimeout=20 ls6 \
          "tail -12 \$(ls $REPO/logs/*.$id.out $REPO/scripts/logs/*.$id.out 2>/dev/null) 2>/dev/null | grep -v '^\$' | tail -12" 2>/dev/null || true
        ;;
    esac
  done <<< "$tbl"

  # Recount what is still not terminal.
  remaining=$(echo "$tbl" | awk -v t="$TERMINAL" '$3 !~ t' | grep -c . || true)
  [ "$remaining" -gt 0 ] && sleep 45
done
echo "[ls6] all jobs terminal: $JOBS"
