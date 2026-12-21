set -eu
pids=()
export OPENBLAS_NUM_THREADS=1
for n in 1 22 4;do python evidence.py $n >ev$n 2>&1 & pids+=($!)
done
for n in 1 22;do python evidence.py $n norvs >evar$n 2>&1 & pids+=($!)
done
python evidence.py 4 allrv >evar4 2>&1 & pids+=($!)
status=0
for pid in "${pids[@]}"; do wait "$pid" || status=1; done
exit "$status"
