#!/usr/bin/env bash
set -eu
test "$#" = 3 || { echo 'Usage: run.sh map.mtz seq.fa NEW_OUTPUT_DIR'; exit 2; }
map=$(realpath "$1")
seq=$(realpath "$2")
out=$(realpath -m "$3")
test ! -e "$out"
cd "$(dirname "$0")"
export PYTHONPATH="$PWD/../../src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
exec python build_v31.py "$map" "$seq" "$out"
