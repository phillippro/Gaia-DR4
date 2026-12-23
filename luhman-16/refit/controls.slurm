#!/bin/bash
#SBATCH --job-name=l16checks
#SBATCH --partition=64c512g
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --time=01:30:00
#SBATCH --output=work/checks-%j.log
set -eu
umask 077
module load gcc/12.3.0 miniconda3/24.7.1
module list
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export REFIT_COMPILER="$(g++ --version | head -1)"
test -f engine.so
bash controls.sh "$SLURM_CPUS_PER_TASK"
