#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=05:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3750M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
source operations/pi_eso_env.sh
export PYTHONPATH="$dst/io"
export LD_LIBRARY_PATH="$dst/toolchain/local/lib:$LD_LIBRARY_PATH"
python -u gravity/calibrate19.py "$@"
date -u
