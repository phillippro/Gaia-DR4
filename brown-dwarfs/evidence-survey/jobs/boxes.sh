#!/bin/bash
#SBATCH --job-name=bd_regions
#SBATCH --partition=cpu
#SBATCH --time=00:50:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3000M
#SBATCH --array=0-83%5
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
export BD_LINKS=flex
case "$((i/6))" in
 2|6|10|13) export BD_LINKS=normal;;
 9) export BD_LINKS=more;;
esac
python -u scripts/boxes.py "$i" "${1:-15}" "${2:-8}" "${3:-main}"
date -u
