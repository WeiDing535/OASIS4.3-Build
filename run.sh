#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")" && pwd)
base=$(realpath -e "${1:-$repo/baseline}")
export PYTHONPATH="$repo/src"
OASIS_REFINE=$(realpath -e "${OASIS_REFINE:?Set OASIS_REFINE}")
export OASIS_REFINE
out=$(mktemp -d "${TMPDIR:-/tmp}/insulin-v05-XXXXXX")
echo "$out"
cp "$repo"/scripts/{beam,build,choose,finish,omit,pool_frag,quality,rebuild,write_work_feedback}.py "$repo"/scripts/*.sh "$out/"
ln -s "$repo/models" "$out/models"
cd "$out"
source env.sh
mkdir inputs
cp "$base"/inputs/{native,map_phases}.mtz inputs/
cp "$base"/insulin-chains.fasta .
cp "$base"/joined/primary_model.cif base.cif
"$py" write_work_feedback.py "$base"/joined/primary_refined.mtz inputs/native.mtz initial.mtz
"$py" omit.py
"$py" write_work_feedback.py omit/refined.mtz inputs/native.mtz work.mtz
pids=()
for i in 0 1 2 3; do
 "$py" beam.py "$i" 360 >"b$i.log" 2>&1 &
 pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
bash run_build.sh
"$py" choose.py beam{0..3}
bash polish.sh
