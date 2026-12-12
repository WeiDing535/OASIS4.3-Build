#!/usr/bin/env bash
set -euo pipefail
source_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=$(cd "$source_dir/../.." && pwd)
g=$root/experiments/insulin-v02/inputs
native=$g/native.mtz
py=${PYTHON:-python3}
export PYTHONPATH="$root/src" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset CCP4 CCP4_ROOT CCP4_SCR PHASEBUILD_PYTHON
run=$(mktemp -d "${TMPDIR:-/tmp}/insulin-v02-run-XXXXXX")
echo "$run"
cd "$run"
"$py" "$source_dir/write_work_feedback.py" "$g/refined.mtz" "$native" work.mtz
"$py" "$source_dir/trial.py" assigned
"$py" "$source_dir/write_work_feedback.py" assigned/finish/refined.mtz "$native" assigned-work.mtz
"$py" "$source_dir/fit_gap.py" 1 0 >loop1.log &
first=$!
"$py" "$source_dir/fit_gap.py" 0 2 2 >trim2.log &
second=$!
wait "$first"
wait "$second"
"$py" "$source_dir/merge.py" complete 2
"$py" "$source_dir/finish.py" complete/built.cif complete 0.15
"$py" "$source_dir/write_work_feedback.py" complete/finish/refined.mtz "$native" complete-work.mtz
"$py" "$source_dir/rebuild.py" complete/finish/model.cif complete-work.mtz repacked.cif
"$py" "$source_dir/finish.py" repacked.cif repacked 0.15
"$py" "$source_dir/write_work_feedback.py" repacked/finish/refined.mtz "$native" repacked-work.mtz
"$py" "$source_dir/rebuild.py" repacked/finish/model.cif repacked-work.mtz polish.cif
"$py" "$source_dir/finish.py" polish.cif polish 0.15
"$py" "$source_dir/publish.py"
