set -e
until [ $(grep -l ' 18000 ' imp[23]*_* |wc -l) -eq 8 ];do sleep 3;done
sleep 1
python test41.py > testlog &
python checkdyn.py > dynlog &
python blend.py > blendlog &
python compare.py > comlog
wait
