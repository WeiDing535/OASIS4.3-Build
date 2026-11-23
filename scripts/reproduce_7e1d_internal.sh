#!/usr/bin/env bash
set -euo pipefail

if (( $# < 2 )); then
    echo "Usage: bash $0 CCP4_ROOT OUTPUT [additional run_sad_to_model.py options]" >&2
    exit 2
fi
runtime=$1
output=$2
shift 2
root="$(cd "$(dirname "$0")/.." && pwd)"
inputs="$root/validation_ten_cases/inputs/7E1D"
python="${PHASEBUILD_PYTHON:-python3}"
reference="${OASIS_REFERENCE:-$runtime/lib/data/reference_structures/reference-1tqw.mtz}"

exec "$python" -u "$root/run_sad_to_model.py" \
    --method pplus_internal --internal-dm-backend mlhl --building-recipe pipeline \
    --sad "$inputs/selected_sad.mtz" --native "$inputs/native.mtz" \
    --sequence "$inputs/building.fasta" --heavy "$inputs/refined_heavy.pdb" \
    --ccp4-root "$runtime" --reference "$reference" --output "$output" \
    --copies 2 --elements Se --fpp Se=3.8357741149160507 --wavelength 0.97852 \
    --seed 123 --max-neighbors 600 --max-per-target 48 --trust-kl 0.0005 \
    --dm-cycles 40 --rounds 10 --free-value 0 \
    --refine-engine minirefmac --refine-profile retain-dm \
    --select-work-round --final-amplitude-refine --no-trust-cleanup "$@"
