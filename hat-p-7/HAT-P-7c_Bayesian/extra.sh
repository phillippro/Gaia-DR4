export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for job in "four 8 400" "drop 9 350" "wide 10 350" "noTTV 11 350" "noGaia 12 400" "base 13 700"; do
 set -- $job; MODE=$1 python bayes.py $2 $3 > $1$2.log 2>&1 &
done
wait
