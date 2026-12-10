#!/usr/bin/env bash
# Build the ceexp wheel, install it into a throwaway venv and run every paper
# verifier (paper*/verify_*.py and papers/*/verify_*.py) against the INSTALLED
# package: no PYTHONPATH, working directory != repository root.
#
# Usage: scripts/verify_from_wheel.sh
# Note: the verifiers prepend <repo>/src to sys.path themselves, so this script
# copies each paper directory (plus nothing else) into a temp tree to make a
# src/ import impossible, and asserts that ceexp resolves to the venv.
set -euo pipefail
unset PYTHONPATH

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

echo "=== Building wheel ==="
if python3 -c 'import build' 2>/dev/null; then
  python3 -m build --wheel --outdir "$WORK/dist" "$ROOT"
elif command -v uv >/dev/null 2>&1; then
  uv build --wheel --out-dir "$WORK/dist" "$ROOT"
else
  python3 -m pip install --quiet build
  python3 -m build --wheel --outdir "$WORK/dist" "$ROOT"
fi

python3 -m venv "$WORK/venv"
"$WORK/venv/bin/python" -m pip install --quiet --no-deps "$WORK"/dist/*.whl
PY="$WORK/venv/bin/python"

# Mirror the repo layout without src/ so verifiers' REPO_ROOT/src fallback
# cannot find the source tree (tests/ is copied for paper2/verify_paper2.py).
mkdir -p "$WORK/tree"
shopt -s nullglob
for d in "$ROOT"/paper*/ "$ROOT"/papers/*/; do
  rel="${d#"$ROOT"/}"
  mkdir -p "$WORK/tree/$rel"
  cp -R "$d". "$WORK/tree/$rel"
done
# Some verifiers read shared top-level files (refs, docs); copy if present.
for extra in tests refs docs README.md pyproject.toml; do
  [ -e "$ROOT/$extra" ] && cp -R "$ROOT/$extra" "$WORK/tree/$extra"
done

cd "$WORK/tree"
CE_FILE="$("$PY" -c 'import ceexp;print(ceexp.__file__)')"
echo "ceexp imported from: $CE_FILE"
case "$CE_FILE" in
  "$WORK"/venv/*) ;;
  *) echo "ERROR: ceexp is not imported from the venv" >&2; exit 1 ;;
esac

failed=0
for d in paper*/ papers/*/; do
  [ -d "$d" ] || continue
  [ "$d" = "papers/" ] && continue
  for script in "${d}"verify_*.py; do
    echo "=== Verifying $script (installed wheel) ==="
    if ! (cd "$d" && "$PY" -c 'import ceexp,sys;print("ceexp:",ceexp.__file__)' \
            && "$PY" "$(basename "$script")"); then
      echo "ERROR: verification failed: $script" >&2
      failed=1
    fi
  done
done
exit "$failed"
