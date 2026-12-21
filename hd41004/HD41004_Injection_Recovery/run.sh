set -eu
export OPENBLAS_NUM_THREADS=1
python pixels.py > pixels.log
python more.py > more.log
python recover.py > obs.log
python fast.py > fast.log
python coverage.py 311 direct > exact.log
for s in 311 812; do python coverage.py $s linear > lin$s.log; done
python boundary.py > boundary.log
python stress.py > stress.log
python plot.py
