export OPENBLAS_NUM_THREADS=1
python reduce.py && python calibrate.py |tee check.log
sed "s/'al.txt'/'cal.txt'/;s/'new'+mode/'test'+mode/" new.py > testfit.py
for m in corr slow strong astro rv low high;do python testfit.py $m 31 >$m.out 2>&1 & done
python testfit.py corr 87 >rep.out 2>&1 &
wait
