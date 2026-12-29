for k in 3 22 31;do for i in 1 2; do python infer.py $k $i 0 7000 > out${k}_$i 2>&1 & done;done
python infer.py 3 1 1 5000 > out3K_1 2>&1 &
wait
