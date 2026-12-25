#!/bin/sh
# Usage: scripts/check_axioms.sh PXX   (run from lean_formalizacion/)
# Prints `#print axioms` for every theorem declared in LeanFormalizacion/PXX.lean
# and fails if any declaration uses sorryAx or an axiom outside the accepted set.
set -eu
M="$1"
F="LeanFormalizacion/$M.lean"
T=$(mktemp /dev/shm/axioms_XXXX.lean)
echo "import LeanFormalizacion.$M" > "$T"
NS=$(grep -m1 -E "^namespace " "$F" | awk "{print \$2}")
grep -E "^(theorem|lemma) " "$F" | awk "{print \$2}" | while read -r n; do
  echo "#print axioms $NS.$n" >> "$T"
done
lake env lean "$T" > "$T.out" 2>&1 || true
cat "$T.out"
if grep -q "sorryAx" "$T.out"; then echo "FAIL: sorryAx"; exit 1; fi
if grep -oE "\[[^]]*\]" "$T.out" | tr -d '[]' | tr ',' '\n' | sed 's/ //g' | grep -vE '^(propext|Classical.choice|Quot.sound)?$' | grep -q .; then
  echo "FAIL: non-standard axiom"; exit 1
fi
if grep -q "error" "$T.out"; then echo "FAIL: error"; exit 1; fi
echo "OK: $(grep -c 'depends on axioms\|does not depend' "$T.out") declarations checked"
rm -f "$T" "$T.out"
