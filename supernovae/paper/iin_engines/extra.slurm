#!/bin/bash
#SBATCH --job-name=sn15da-extra
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500M
#SBATCH --array=0-5%6
#SBATCH -o logs/extra-%A_%a.out
#SBATCH -e logs/extra-%A_%a.err
set -eo pipefail
umask 077
module load gcc/12.3.0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
task=$SLURM_ARRAY_TASK_ID
sha256sum --check runner.sha
sha256sum --check controls/checks.sha
sha256sum --check extra/checks.sha
bin=extra/smc_$task
g++ -std=c++17 -Wall -O3 extra/smc.cpp -o "$bin"
g++ -std=c++17 -Wall -O3 extra_checks.cpp -o "$bin.check"
"$bin.check"
while read -r index mode m rep seed n steps; do
  if [[ "$index" != "$task" ]]; then continue; fi
  base=results/run_${mode}_${m}_${rep}
  if test -e "$base.done"; then echo "$base already complete"; continue; fi
  "$bin" "$m" "$mode" "$n" "$steps" "$seed" "$base"
  echo "$SLURM_ARRAY_JOB_ID $task $seed $n $steps" > "$base.done"
  date -u
done < extra/plan.tsv
