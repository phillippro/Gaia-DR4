export OPENBLAS_NUM_THREADS=1
for n in 1 22 4;do for seed in 101 252;do python run.py $n $seed >log${n}_$seed 2>&1 & done;done
wait
