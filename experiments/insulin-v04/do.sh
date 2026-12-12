set -e
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MINIREFMAC_ROOT=$PWD/first PYTHONPATH=$PWD/../github-insulin-v02/src
py=../.oasis-env/bin/python
"$py" starter.py
"$py" write_work_feedback.py anchor/finish/refined.mtz inputs/native.mtz anchor-work.mtz
