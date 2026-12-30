#!/bin/bash
#SBATCH --job-name=bd_linkgl
#SBATCH --partition=cpu
#SBATCH --time=01:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=0-9%3
source operations/common.sh
export BD_LINKS=more
kind="$1"
if [[ $kind == test ]]; then
  python -u gl229/bridge_pair.py test
  python -u gl229/bridge_pair.py base 1 0 1 0 4096 8
else
  idx=$SLURM_ARRAY_TASK_ID
  python -u gl229/bridge_pair.py "$kind" $((idx/2%5)) "$2" $((idx%2)) $(($3+idx/10)) "${4:-12288}" "${5:-8}"
fi
date -u
