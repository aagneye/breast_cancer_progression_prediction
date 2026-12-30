#!/bin/sh
# Run every test file in its own process, side by side. Exit code is non-zero if any fail.
cd "$(dirname "$0")/.." || exit 2
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
ls tests/test_*.py | xargs -P 4 -I{} sh -c '
  out=$(.venv/Scripts/python.exe -m pytest "$1" 2>&1); code=$?
  printf "== %s\n%s\n" "$1" "$(printf "%s" "$out" | tail -n "${LINES_EACH:-6}")"; exit $code' _ {}
