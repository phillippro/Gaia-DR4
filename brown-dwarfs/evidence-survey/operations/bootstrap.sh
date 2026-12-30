#!/bin/bash
#SBATCH --job-name=bd_env
#SBATCH --partition=debug
#SBATCH --time=00:16:00
#SBATCH --cpus-per-task=2
#SBATCH --ntasks=1
#SBATCH --mem=3500M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -eo pipefail
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1
module load gcc/12.3.0 python/3.11.7-gcc-12.3.0
hostname
date -u
g++ --version |head -1
python3 -V
module -t list > logs/modules.txt 2>&1
python3 -m venv env
source env/bin/activate
export PIP_DISABLE_PIP_VERSION_CHECK=1
if [ -z "${https_proxy:-}" ] && [ -z "${HTTPS_PROXY:-}" ]; then
    export http_proxy=http://proxy.pi.sjtu.edu.cn:3004/ https_proxy=http://proxy.pi.sjtu.edu.cn:3004/
fi
python -m pip install --no-cache-dir --timeout 12 --retries 1 --only-binary=:all: 'numpy==1.26.4' 'scipy==1.13.1' 'dynesty==2.1.5' 'threadpoolctl==3.5.0' || python -m pip install --no-cache-dir --timeout 15 --retries 1 --index-url https://pypi.org/simple --only-binary=:all: 'numpy==1.26.4' 'scipy==1.13.1' 'dynesty==2.1.5' 'threadpoolctl==3.5.0'
python -m pip freeze >logs/requirements.txt
python -c 'import numpy,scipy,dynesty;print(numpy.__version__,scipy.__version__,dynesty.__version__)'
python -m pip install --no-cache-dir --timeout 15 --retries 1 'rebound==4.4.10' || echo 'Separate stability build needed'
python -m pip freeze
date -u
