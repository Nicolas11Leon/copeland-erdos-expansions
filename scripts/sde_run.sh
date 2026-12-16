#!/usr/bin/env bash
# Runs a program on a CPU emulated by Intel SDE: sde_run.sh -icx program [args...]
#
# The CI uses it as the cargo runner of the job `sde` (ADR-0012). $SDE is the path of
# sde64. Pin, on which SDE is built, maps its own memory among the program's. With the
# address randomization of current kernels, a mapping that the program asks for can land
# on one of Pin's: Pin then stops the program with status 127 ("overlapping with existing
# Pin mapping"), at start-up or in the middle of a run. -pin-memory-range keeps Pin's
# memory between 16 and 24 TiB, far below where the kernel places the program, its
# libraries and its mappings (from about 85 TiB up). On a Linux 7.0 kernel, 8 of 8 runs of
# the properties of ceexp_core passed with it, against 2 of 8 without it and 5 of 8 with
# the randomization off. That failure is still retried, at most twice; every other exit
# status, the failures of the program included, is returned unchanged.
set -uo pipefail
cpu="$1"
shift
log="$(mktemp)"
trap 'rm -f "$log"' EXIT
for attempt in 1 2 3; do
    "$SDE" "$cpu" -pin-memory-range 0x100000000000:0x180000000000 -- "$@" 2>"$log"
    status=$?
    cat "$log" >&2
    if [ "$status" -eq 127 ] && grep -q "overlapping with existing Pin mapping" "$log"; then
        echo "sde_run.sh: Pin could not place a mapping of the program (attempt $attempt of 3)" >&2
        continue
    fi
    exit "$status"
done
exit 127
