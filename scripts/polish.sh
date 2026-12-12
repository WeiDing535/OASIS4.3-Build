#!/usr/bin/env bash
set -eu
source env.sh
"$py" write_work_feedback.py primary_refined.mtz inputs/native.mtz refined-work.mtz
mkdir repack
"$py" rebuild.py primary_model.cif refined-work.mtz repack/input.cif
"$py" finish.py repack/input.cif repack .15
"$py" choose.py beam{0..3} repack
