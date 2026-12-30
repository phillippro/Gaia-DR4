#!/bin/bash
#SBATCH --job-name=bd_lutail
#SBATCH --partition=cpu
#SBATCH --time=03:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
python -u twins/tails.py "$@"
date -u
