#!/usr/bin/env bash
# Runs a program on a CPU emulated by Intel SDE: sde_run.sh -icx program [args...]
#
# The CI uses it as the cargo runner of the job `sde` (ADR-0012). $SDE is the path of
# sde64. Pin, on which SDE is built, sometimes fails to start the program because one of
# its own memory mappings overlaps one that the program asks for; it then exits with
# status 127 before the program runs. Only that start-up failure is retried, at most twice;
# every other exit status, the failures of the program included, is returned unchanged.
set -uo pipefail
cpu="$1"
shift
log="$(mktemp)"
trap 'rm -f "$log"' EXIT
for attempt in 1 2 3; do
    "$SDE" "$cpu" -- "$@" 2>"$log"
    status=$?
    cat "$log" >&2
    if [ "$status" -eq 127 ] && grep -q "overlapping with existing Pin mapping" "$log"; then
        echo "sde_run.sh: Pin could not start the program (attempt $attempt of 3)" >&2
        continue
    fi
    exit "$status"
done
exit 127
