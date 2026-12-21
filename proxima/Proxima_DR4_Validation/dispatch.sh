set -e
export OPENBLAS_NUM_THREADS=1
bash run.sh >run.log 2>&1 &
pid=$!
while [ ! -s testfit.py ];do sleep 1;done
python validate.py >cv.log &
for m in corr slow;do python injection.py $m 88 >inj$m.log & done
python block.py corr 88 >block.log &
wait
