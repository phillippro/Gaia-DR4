#!/bin/bash
#SBATCH --job-name=bd_glA
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=activity GJ_PHASES="$1" GJ_CLOCK=bary
i=$SLURM_ARRAY_TASK_ID
if [[ $2 == test ]];then
 python -u gl229/extended_A.py test base "$((5+i/2))" "$((i%2))" 0 0
else
 a=(base shared night night_shared)
 if [[ $2 == calib ]];then a=(base night);fi
 python -u gl229/extended_A.py "$2" "${a[i/16]}" "$((5+i/4%4))" "$((i/2%2))" "$((i%2))" "${@:3}"
fi
date -u
