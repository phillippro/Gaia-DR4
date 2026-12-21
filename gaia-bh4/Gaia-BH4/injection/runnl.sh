export OPENBLAS_NUM_THREADS=1
seq 0 23 | xargs -n1 -P5 python nonlinear.py
