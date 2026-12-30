#!/bin/bash
#SBATCH --job-name=bd_rcell
#SBATCH --partition=cpu
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=4200M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=surface
python -u scripts/cell_odds.py "$1" "$2" "${3:-15}"
date -u
