set -e
export OPENBLAS_NUM_THREADS=1
python -u calibrate.py > results.txt &
pid=$!
python -u robust.py > variants.txt
wait "$pid"
cat results.txt variants.txt
python ratio.py > ratio.txt; cat ratio.txt
python plot.py
python split.py > split.txt
