set -eu
repo=$(realpath ../review-2026-11-30/dev/OASIS4.3-Build)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$repo/src
unset CCP4 CCP4_ROOT CCP4_SCR PHASEBUILD_PYTHON
../.oasis-env/bin/python export_sites.py
pids=()
for hand in plus minus; do
 ../.oasis-env/bin/python -u "$repo/run_sad_to_model.py" --sad "$PWD/sad.mtz" --sequence "$PWD/insulin-chains.fasta" --heavy "$PWD/$hand.pdb" --elements S --wavelength 2.0 --auto-fpp --input-columns --copies 1 --solvent-fraction .40 --dm-cycles 40 --no-build-model --output "$PWD/$hand" >"$hand.log" 2>&1 &
 pids+=("$!")
done
for p in "${pids[@]}"; do wait "$p"; done
