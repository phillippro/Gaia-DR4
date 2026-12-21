export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for job in 'joint 31 700' 'joint 32 700' 'joint 33 700' 'broad 34 450' 'tight 35 450' 'red 36 450' 'omit 37 450' 'pair 38 450';do set -- $job; MODE=$1 python kbayes.py $2 $3 > $1$2.log 2>&1 & done
wait
