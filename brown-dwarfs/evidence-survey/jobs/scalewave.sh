#!/bin/bash
#SBATCH --job-name=bd_wave
#SBATCH --partition=cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more GJ_PHASES="$1" GJ_CLOCK=bary
i=$SLURM_ARRAY_TASK_ID
a=(base night omit scale)
python -u gl229/scale_test.py "${a[i/8]}" $((1-i/4%2)) $((i/2%2)) $((i%2)) "$2" "$3" "$4"
date -u
