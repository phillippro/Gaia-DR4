set -e
export OPENBLAS_NUM_THREADS=1
python prep.py
python measure.py > mlog
python scan.py > scan.log
for spec in "gaia 0 30" "single 0 30" "joint 35 30" "joint10 35 10" "joint100 35 100" "joint60 60 30" "jointsingle 35 30"; do python fit.py $spec; done
python repeat.py jointcheck 35 30
python summary.py
