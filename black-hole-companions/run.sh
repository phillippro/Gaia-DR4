set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for script in model scan outer diag summarize second validate robust radius empirical emp_radius audit; do
 python "$script.py"
done
