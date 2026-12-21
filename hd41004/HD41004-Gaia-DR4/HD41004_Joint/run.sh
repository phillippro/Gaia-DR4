set -eu
export OPENBLAS_NUM_THREADS=1
g++ -fPIC -shared -O3 rv.cpp -o rv.so
for seed in 15 42; do
 for m in 0 1 2; do
  python rv.py $m $seed > rv${m}_${seed}.log
  python joint.py $m $seed > j${m}_${seed}.log
 done
 for f in 0 1; do
  python independent.py $seed $f > check${f}_${seed}.log
  python joint.py $((3+f)) $seed >> check${f}_${seed}.log
 done
done
python summarize.py
python figure.py
