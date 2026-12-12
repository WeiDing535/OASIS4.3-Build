# OASIS Insulin v0.5

[中文说明与运行指南](README.zh-CN.md) · [Model](results/primary_model.cif) · [Reflections](results/primary_refined.mtz) · [Metrics](results/summary.json)

This branch packages the terminal rebuilding stage for the Insulin benchmark. It starts from the included [v0.4](https://github.com/WeiDing535/OASIS4.3-Build/tree/experiment/insulin-v04) outputs. To start from raw SAD observations, run v0.4 first and pass its output directory to this stage.

| Metric | v0.4 | v0.5 |
|---|---:|---:|
| R-work | 28.88% | 25.59% |
| R-free | 28.70% | 27.91% |
| Matched Cα atoms | 46/51 | 51/51 |
| Matched N–Cα–C groups | 42/51 | 51/51 |
| Correct residue type with matched Cα | 43/51 | 51/51 |

## Run on Linux

Use Bash, Python 3.12 and a separate OASIS-Refine deployment. Set OASIS_REFINE to its root directory. The runtime must include its restraint data. The versions in requirements.txt reproduce the numerical environment used here.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OASIS_REFINE=/absolute/path/to/OASIS-Refine
bash run.sh
```

The first line gives a fresh working directory. The default run uses baseline/. To use another completed Insulin v0.4 run, use `bash run.sh /path/to/v04-run`. Look for primary_model.cif, primary_refined.mtz and summary.json in the printed directory.

## Validation

The builder identifies weak density, removes the affected tail and refines the remaining structure. Four searches grow the tail using backbone geometry, sequence and density. Full-length candidates must have no severe contacts and at most six weakly supported atoms. The lowest R-work wins. A second selection includes the rebuilt side chains.

The reference coordinates in validation/ are used only by the optional audit. From the repository root, set RUN to the printed directory, then run

```bash
repo=$PWD
(cd "$RUN" && PYTHONPATH="$repo/src" python "$repo/scripts/audit.py" repack)
```

The archived model uses the repack stage. For a different result, use the stage named in summary.json. The coordinate cutoff is 1 Å. Two side-chain atoms have weak support. This single case was used repeatedly during development. R-free alone cannot establish performance on other structures.

The bundled Python modules and 1TQW-derived statistical models are adapted from OASIS4.3-Build commit ffde3a45f716762bb056e3040411a27e78df5cc1. The reference coordinates come from that commit's Insulin validation set. Maintained by DingWei, Institute of Physics, Chinese Academy of Sciences. See [LICENSE](LICENSE).
