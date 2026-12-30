#!/bin/bash
#SBATCH --job-name=bd_gqc
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
case "$1" in
 young)
   for rep in 0 1;do
      python -u young/scan.py "$((i+rep*25))" strict strict 11 9
   done ;;
 *) python -u young/strict.py "$1" "$i" ;;
esac
date -u
