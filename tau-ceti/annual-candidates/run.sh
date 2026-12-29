set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python corr.py > correlation.log
python fit.py > fitlog
python injection.py > ilog
python stats.py > stats.log
python local.py
python polish.py
python offsets.py > off.log
python verify.py > verify.log
