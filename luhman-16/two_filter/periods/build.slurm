#!/bin/bash
#SBATCH --job-name=l16-range-build
#SBATCH --partition=amdlow
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem=3G
#SBATCH --time=00:10:00
#SBATCH --output=work/build-%j.log
set -eu
umask 077
export PATH="$HOME/anaconda3/bin:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 BLIS_NUM_THREADS=1
/usr/bin/g++ --version | head -1
python3.10 -c "import numpy, scipy, sys; print(sys.version, numpy.__version__, scipy.__version__)"
make -B exact.so CXX=/usr/bin/g++ CXXFLAGS='-O3 -std=c++17 -Wall -Wextra -fPIC -march=x86-64 -mavx2 -mfma'
sha256sum ../../refit/work/*.npz
ls -l exact.so ../joint.so
