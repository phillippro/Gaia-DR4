set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="..:${PYTHONPATH:-}"
if [ ! -f refs.csv ]; then
 (cd .. && python setup_data.py)
 for f in colors.csv geometry.csv visits.csv.gz refs.csv training.csv training.parquet; do cp "../$f" .; done
fi
python restore.py
python control.py frozen
python summarize_controls.py
python coverage.py
python stability.py
