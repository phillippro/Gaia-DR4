#!/bin/bash
#SBATCH --job-name=l16refit
#SBATCH --partition=64c512g
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --time=02:00:00
#SBATCH --output=work/refit-%j.log
set -eu
umask 077
module load gcc/12.3.0 miniconda3/24.7.1
module list
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export REFIT_COMPILER="$(g++ --version | head -1)"
export CXXFLAGS="-O3 -std=c++17 -Wall -Wextra -fPIC -march=native"
make -B engine.so
python -u - <<'PY'
from fitter import *
d = dict(np.load('work/joint.npz'))
print("NumPy", np.__version__)
x, z, _ = fit(d)
np.testing.assert_allclose(x[LL], d['solution'][LL], atol=1e-6, rtol=0.)
np.testing.assert_allclose(z[:, 0], d['diag'][:, 0], atol=1e-5)
a = scan(d, d['y'], [(0,TARGET), (1,TARGET)])
print('Cross-platform check', a['states'][0, :, LL], a['peaks'][0, 0, 0])
PY
python -u campaign.py --workers "$SLURM_CPUS_PER_TASK" "$@"
