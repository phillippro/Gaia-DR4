#!/bin/bash
#SBATCH --job-name=bd_jointfuture
#SBATCH --partition=cpu
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2450M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
a=($1)
i=$SLURM_ARRAY_TASK_ID
if [[ $2 == attach ]];then
    python -u spectral/attach_sky.py "${a[i%2]}" $((i/2))
else
    python -u spectral/joint_future.py "${a[i%2]}" $((i/2)) "$3"
fi
date -u
