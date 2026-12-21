export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for job in "base 1 550" "base 2 500" "old 3 350" "quad 4 350" "floor 5 350" "replace 6 350" "pre 7 350"; do
 set -- $job; MODE=$1 python bayes.py $2 $3 > $1$2.log 2>&1 &
done
wait
