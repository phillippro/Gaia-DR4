set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in prepare joint search posterior export dynamics inject limits ncheck ncurve nlimits extra_limits plots verify; do
 python "$s.py"
done
