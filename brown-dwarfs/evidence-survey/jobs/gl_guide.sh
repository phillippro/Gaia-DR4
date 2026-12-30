#!/bin/bash
#SBATCH --job-name=bd_glguide
#SBATCH --partition=cpu
#SBATCH --time=07:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=5200M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export GJ_PHASES=all GJ_CLOCK=bary BD_LINKS=more
i=$SLURM_ARRAY_TASK_ID
case "$1" in
test)
 python -u gl229/guide_stage.py "$i" "$2" 81 1.5 test;;
pair)
 python -u gl229/balanced.py base "$((2*i))" 4 "$3" "$2" 8 run
 python -u gl229/extra_velocity.py base "$((2*i))" "$3" 4 16384
 python -u gl229/mass_gap.py base "$i" 4 "$(($3+11))" "$2" 8 run
 python -u gl229/gap_predict.py base "$i" 4 "$(($3+11))" 16384;;
triple)
 python -u gl229/guide_stage.py "$i" "$2" "$3" "$4" run
 python -u gl229/extra_velocity.py base "$((2*i+1))" "$3" 4 16384;;
esac
date -u
