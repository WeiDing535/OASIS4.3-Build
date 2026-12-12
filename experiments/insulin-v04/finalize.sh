#!/usr/bin/env bash
set -euo pipefail
source_dir=$(cd "$(dirname "$0")" && pwd)
cd "$source_dir"
py=$source_dir/../.oasis-env/bin/python
native=$source_dir/inputs/native.mtz
export PYTHONPATH="$source_dir/../github-insulin-v02/src" MINIREFMAC_ROOT="$source_dir/first" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset CCP4 CCP4_ROOT CCP4_SCR PHASEBUILD_PYTHON
cd joined
"$py" "$source_dir/pick.py" complete
"$py" "$source_dir/finish.py" complete/built.cif complete 0.15
"$py" "$source_dir/write_work_feedback.py" complete/finish/refined.mtz "$native" complete-work.mtz
"$py" "$source_dir/rebuild.py" complete/finish/model.cif complete-work.mtz repacked.cif
"$py" "$source_dir/finish.py" repacked.cif repacked 0.15
"$py" "$source_dir/write_work_feedback.py" repacked/finish/refined.mtz "$native" repacked-work.mtz
"$py" "$source_dir/rebuild.py" repacked/finish/model.cif repacked-work.mtz polish.cif
"$py" "$source_dir/finish.py" polish.cif polish 0.15
"$py" "$source_dir/publish.py"
