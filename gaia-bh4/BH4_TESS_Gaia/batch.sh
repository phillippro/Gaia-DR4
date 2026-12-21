export OPENBLAS_NUM_THREADS=1
for s in 71 89;do for m in base circ;do python joint.py $m $s >$m$s.log 2>&1 & done;done
python joint.py pix 71 >pix71.log 2>&1 &
python joint.py loose 71 >loose71.log 2>&1 &
wait
