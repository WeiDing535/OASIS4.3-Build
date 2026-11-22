#!/usr/bin/env bash
# End-to-end check of the in-house engines with the CCP4 building recipe.
# Set PHASEBUILD_CCP4 for a nonstandard CCP4 location and install both OASIS
# engines in PHASEBUILD_PYTHON before running.
set -euo pipefail
cd "$(dirname "$0")/../.."   # repository root

PY="${PHASEBUILD_PYTHON:-python3}"
INS=validation_ten_cases/inputs/7E1D
ROUNDS="${ROUNDS:-2}"
DM_ENGINE="${DM_ENGINE:-handdm}"
REFINE_ENGINE="${REFINE_ENGINE:-minirefmac}"
OUT="${OUT:-work/inhouse/7E1D_${DM_ENGINE}_${REFINE_ENGINE}_pipeline}"

# Refuse to overwrite an existing run directory instead of deleting it: the
# previous results are the comparison baseline and must not be destroyed.
if [ -e "$OUT" ]; then
  echo "output directory already exists: $OUT" >&2
  echo "set OUT to a fresh directory to run again" >&2
  exit 2
fi

export PHASEBUILD_PYTHON="$PY"
"$PY" -u run_sad_to_model.py \
  --phase-cycles 100 --dm-cycles 40 --rounds "$ROUNDS" --free-value 0 \
  --seed 20261023 --aoe 0.5 --triplet-weight 0.1 --kmin 0.03 --max-neighbors 600 \
  --build-model --auto-hand --input-columns \
  --building-recipe pipeline \
  --no-canonical-dm-seed --no-per-round-cleanup \
  --dm-engine "$DM_ENGINE" --dm-solvent 0.5 --dm-mask-radius 3.0 --dm-anisotropy \
  --trust-kl 0.0005 --trust-cleanup --no-trust-stability --trust-wang-radius 8.0 \
  --feedback-cycles 0 \
  --refine-engine "$REFINE_ENGINE" \
  --method pplus_bundled --copies 2 --max-per-target 48 \
  --elements Se --wavelength 0.97852 --fpp "Se=3.8357741149160507" --fcalc fc \
  --auto-fpp \
  --sad "$INS/selected_sad.mtz" \
  --native "$INS/native.mtz" \
  --sequence "$INS/building.fasta" \
  --heavy "$INS/refined_heavy.pdb" \
  --output "$OUT"
