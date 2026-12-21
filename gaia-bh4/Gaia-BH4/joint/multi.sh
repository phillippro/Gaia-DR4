set -eu
pids=()
export OPENBLAS_NUM_THREADS=1
for n in 1 22 4;do for seed in 101 252;do python run.py $n $seed >log${n}_$seed 2>&1 & pids+=($!)
done;done
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=1; done
exit "$status"
