#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=01:50:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
case $1 in
  sample) python -u spectral/plan_samples.py "$SLURM_ARRAY_TASK_ID";;
  optimize) python -u spectral/plan_choose.py "$SLURM_ARRAY_TASK_ID";;
  validate) python -u spectral/plan_test.py "$SLURM_ARRAY_TASK_ID";;
  rank|choose) python -u spectral/plan_tail.py "$1" "$SLURM_ARRAY_TASK_ID";;
  density) python -u spectral/plan_exact.py "$SLURM_ARRAY_TASK_ID";;
  more) python -u spectral/plan_samples.py "$SLURM_ARRAY_TASK_ID" 32768;;
  refine) python -u spectral/plan_exact.py "$SLURM_ARRAY_TASK_ID" large;;
  *) exit 2;;
esac
