# Insulin recovery experiment v0.2

This case-specific restart uses a previous insulin model (R-free about
35.68%), its assignments and refined reflections, native data, chain
sequences and a density-modified map in `inputs/`. The fragment order,
gap choices and merge sites are specific to this case. This experiment
does not demonstrate blind building from diffraction data alone.

## Run from the repository root

Use the repository Python dependencies and OASIS-Refine (the directory
containing minirefmac/cli.py). Tested with NumPy 1.26.4, SciPy 1.13.1
and Gemmi 0.7.5. No Buccaneer executable is required.

```bash
export MINIREFMAC_ROOT=/absolute/path/to/OASIS-Refine
export PYTHON=/absolute/path/to/venv/bin/python
bash experiments/insulin-v02/run.sh
```

The first output line gives a fresh working directory under TMPDIR
(default /tmp). The script assigns fragments, fits two gaps in parallel,
merges and refines the model, then rebuilds side chains twice.
Feedback maps use working reflections. The selector minimizes R-work
while preserving the initial assignment count and limiting severe clashes.
R-free is reported separately. Repeated development on this case limits
the independence of this benchmark.

## Check the result

Compare primary_model.cif, primary_refined.mtz and summary.json in the
working directory with the snapshots in results/. The selected polish
round had R-work 26.87%, R-free 29.85% and 51 assignments.

For an optional reference comparison after building, run from the
repository root with RUN set to the printed directory. Only this audit
needs the reference PDB.

```bash
repo=$PWD
(cd "$RUN" && PYTHONPATH="$repo/src" "$PYTHON" "$repo/experiments/insulin-v02/check.py" polish)
(cd experiments/insulin-v02 && "$PYTHON" -m unittest choose_round)
```
