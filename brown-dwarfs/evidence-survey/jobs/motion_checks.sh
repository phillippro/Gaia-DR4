#!/bin/bash
#SBATCH --job-name=bd_motion
#SBATCH --partition=cpu
#SBATCH --time=06:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=4500M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export GJ_PHASES=all GJ_CLOCK=bary BD_LINKS=more
i=$SLURM_ARRAY_TASK_ID
model=balanced
if [[ "$3" == 6 ]]; then model=balanced_colour;fi
if [[ "$6" == run || "$6" == finish ]];then
    python -u gl229/"$model".py "$1" "$i" "$2" "$3" "$4" 8 "$6"
fi
if [[ "$6" != gap ]];then
    python -u gl229/extra_velocity.py "$1" "$i" "$3" "$2" "$5"
fi
if ((i%2 == 0));then
    if [[ "$6" != gappred ]];then
        python -u gl229/mass_gap.py "$1" "$((i/2))" "$2" "$(($3+11))" "$4" 8 run
    fi
    python -u gl229/gap_predict.py "$1" "$((i/2))" "$2" "$(($3+11))" "$5"
fi
date -u
