#!/usr/bin/env bash
# Runs independent commands at the same time, for the CI jobs whose parts would otherwise wait
# for one another.
#
#   scripts/run_together.sh NAME COMMAND [NAME COMMAND ...]
#
# Each COMMAND runs in a bash of its own (`bash -euo pipefail -c`), in the current directory and
# with the current environment. Its output appears as it is written, each line after its name in
# brackets, so that a job cut by its timeout still shows how far each part went. When all have
# ended, the output of those that failed is printed again, whole, and then one line per part
# with its result and its time. The exit status is 0 when every part passed and 1 otherwise,
# and no part stops because another failed.
set -uo pipefail

if [ "$#" -lt 2 ] || [ "$(($# % 2))" -ne 0 ]; then
  echo "usage: $0 NAME COMMAND [NAME COMMAND ...]" >&2
  exit 2
fi

logs=$(mktemp -d)
trap 'rm -rf "$logs"' EXIT

names=()
pids=()
while [ "$#" -gt 0 ]; do
  name=$1 command=$2 i=${#names[@]}
  shift 2
  names+=("$name")
  (
    start=$SECONDS
    bash -euo pipefail -c "$command" 2>&1 | tee "$logs/$i" |
      while IFS= read -r line || [ -n "$line" ]; do printf '[%s] %s\n' "$name" "$line"; done
    status=${PIPESTATUS[0]}
    echo "$((SECONDS - start))" > "$logs/$i.seconds"
    exit "$status"
  ) &
  pids+=("$!")
done

statuses=()
for pid in "${pids[@]}"; do
  wait "$pid"
  statuses+=("$?")
done

failed=0
for i in "${!names[@]}"; do
  if [ "${statuses[$i]}" -ne 0 ]; then
    failed=1
    echo "=== ${names[$i]} failed; its whole output:"
    cat "$logs/$i"
    [ -z "$(tail -c 1 "$logs/$i")" ] || echo
  fi
done
echo "=== parts run at the same time"
for i in "${!names[@]}"; do
  if [ "${statuses[$i]}" -eq 0 ]; then result=passed; else result="FAILED (exit ${statuses[$i]})"; fi
  echo "${names[$i]}: $result after $(cat "$logs/$i.seconds") s"
done
exit "$failed"
