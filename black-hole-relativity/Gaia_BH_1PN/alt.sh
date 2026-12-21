export OPENBLAS_NUM_THREADS=1
for n in 1 22;do python run.py $n 777 norvs >alt$n 2>&1 & done
python run.py 4 777 allrv >alt4 2>&1 &
wait
