#!/bin/bash
#SBATCH --job-name=sn15da-block
#SBATCH --partition=cpu
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500M
#SBATCH --array=0-6%7
#SBATCH -o logs/block-%A_%a.out
#SBATCH -e logs/block-%A_%a.err
set -eo pipefail
umask 077
module load gcc/12.3.0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
task=$SLURM_ARRAY_TASK_ID
sha256sum --check runner.sha
sha256sum --check controls/checks.sha
sha256sum holdout.cpp holdout.slurm
bin=controls/held_$task
g++ -O3 -std=c++17 -Wall holdout.cpp -o "$bin"
models=(1 2 3 4 5 4 3)
modes=(0 0 0 0 0 5 6)
m=${models[$task]}
mode=${modes[$task]}
for rep in 0 1 2; do
  seed=$((3200000000+7919*(task*10+rep)))
  base=results/hold_${mode}_${m}_${rep}
  if test -e "$base.done"; then echo "$base already complete"; continue; fi
  "$bin" "$m" "$mode" 4096 24 "$seed" "$base"
  echo "$SLURM_ARRAY_JOB_ID $task $seed 4096 24" > "$base.done"
  date -u
done
