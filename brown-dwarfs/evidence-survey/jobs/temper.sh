#!/bin/bash
#SBATCH --job-name=bd_temper
#SBATCH --partition=cpu
#SBATCH --time=02:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2600M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == fit ]];then
 python -u young/temper.py fit "$i" "$2" "$3"
else
 python -u young/temper.py ratio "$i"
fi
date -u
