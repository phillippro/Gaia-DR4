#!/bin/bash
#SBATCH --job-name=sn15da-fit
#SBATCH --partition=cpu
#SBATCH --time=00:35:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500M
#SBATCH --array=0-14%15
#SBATCH -o logs/fit-%A_%a.out
#SBATCH -e logs/fit-%A_%a.err
set -eo pipefail
umask 077
module load gcc/12.3.0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
task=$SLURM_ARRAY_TASK_ID
sha256sum --check runner.sha
hostname; date -u
for scenario in 0 1 2 3 4; do
i=$((task%5+5*scenario+25*(task/5)))
m=$((1+i%5))
mode=$(((i/5)%5))
rep=$((i/25))
seed=$((2026122900+7919*i))
base=results/run_${mode}_${m}_${rep}
if test -e "$base.done"; then echo "$base already complete"; continue; fi
./smc "$m" "$mode" "${NPART:-4096}" "${NSWEEP:-24}" "$seed" "$base"
date -u
echo "$SLURM_ARRAY_JOB_ID $SLURM_ARRAY_TASK_ID $seed ${NPART:-4096} ${NSWEEP:-24}" > "$base.done"
done
