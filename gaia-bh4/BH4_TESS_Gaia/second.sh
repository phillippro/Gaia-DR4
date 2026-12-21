export OPENBLAS_NUM_THREADS=1
for m in off early late slow lowk highk loosecirc pixcirc;do python joint.py $m 41 >${m}41.log 2>&1 & done;wait
