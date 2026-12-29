set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python ref.py
python compare.py
python cv.py
python experiment.py
python reportstats.py
python intervals.py
python check_refs.py
