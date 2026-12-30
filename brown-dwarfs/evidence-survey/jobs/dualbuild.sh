#!/bin/bash
#SBATCH --job-name=bd_dualbuild
#SBATCH --partition=cpu
#SBATCH --time=00:25:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2150M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
bash paired/build.sh
python -u paired/check.py all verified_base.csv 4
python -u paired/check_extended.py verified_extra.csv 5
date -u
