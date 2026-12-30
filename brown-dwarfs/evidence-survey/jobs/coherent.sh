#!/bin/bash
#SBATCH --job-name=bd_glall
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2300M
#SBATCH --array=0-15%3
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more
i=$SLURM_ARRAY_TASK_ID
kind=$1
if [[ "$kind" == test ]];then
 python -u gl229/coherent.py base 1 0 1 0 3 90 10
 python -u gl229/coherent.py shared 0 1 0 1 3 90 10
else
 k=(base shared)
 if [[ $kind == both ]];then kind=${k[i/8%2]};fi
 python -u gl229/coherent.py "$kind" $((i/4%2)) $((i/2%2)) $((i%2)) "${2:-1}" "${3:-192}" "${4:-0}" "${5:-75}"
fi
date -u
