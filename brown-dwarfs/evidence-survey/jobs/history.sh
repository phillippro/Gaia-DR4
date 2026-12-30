#!/bin/bash
#SBATCH --job-name=bd_hgl
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-9%3
#SBATCH --mem=2300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more
if [[ "$1" == test ]]; then
  python -u gl229/history.py test
  python -u gl229/history.py base 1 0 1 0
else
  i=$SLURM_ARRAY_TASK_ID
  python -u gl229/history.py "$1" $((i/2%5)) "$2" $((i%2)) $(($3+i/10))
fi
date -u
