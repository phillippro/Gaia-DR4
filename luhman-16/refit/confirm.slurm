#!/bin/bash
#SBATCH --job-name=l16holdout
#SBATCH --partition=64c512g
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:30:00
#SBATCH --output=work/holdout-%j.log
set -eu
umask 077
module load gcc/12.3.0 miniconda3/24.7.1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -u confirm.py --workers "$SLURM_CPUS_PER_TASK" "$@"
