export OPENBLAS_NUM_THREADS=1
for n in 1 22 4;do python evidence.py $n >ev$n 2>&1 & done
for n in 1 22;do python evidence.py $n norvs >evar$n 2>&1 & done
python evidence.py 4 allrv >evar4 2>&1 &
wait
